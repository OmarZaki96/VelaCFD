#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adjointOptimisationFoam porosity-based topology
# optimisation written for OpenFOAM v2412 (optimisation/designVariables of
# type topO, nullSpace and ISQP updates, the topOSource porosity of system/fvOptions):
# VelaCFD against what OpenFOAM v2412 computed for the same cases (results
# stored in tests/adjoint/data/v2412Topology). OpenFOAM v1912, which CI
# installs, has no topology optimisation, so the cases are written here: a
# one-inlet, two-outlet box, laminar, meshed by `vela blockMesh`.
#   nullSpace2D  2-D, linear porosity, tanh projection of the Helmholtz-filtered
#                design (growFromWalls), fixed betaMax, PtLosses with a
#                topOVolume constraint, fixed-zero entrance zones
#   darcyBP2D    2-D, BorrvallPetersson porosity, Darcy betaMax, SIMPLEC
#                (consistent from solutionControls), a flowRatePartition
#                constraint with a target, strictMaxDVChange, binary output
#   box3D        3-D with a symmetry plane, adjointOutletVelocityFlux outlets,
#                Darcy betaMax from the inlet hydraulic diameter, a given
#                filter radius, zero-weight uniformityPatch/flowRatePartition
#                objectives, and the fluid-solid interface surfaces
#                (optimisation/topOIsoSurfaces)
#   isqp2D       nullSpace2D updated by ISQP: diag preconditioner, the extra
#                constraint-relaxation variables with c 2
#   isqpBP2D     darcyBP2D updated by ISQP (two constraints): ShermanMorrison
#                preconditioner, targetConstraintReduction 0.5
#   sa2D         nullSpace2D with Spalart-Allmaras (nutUSpaldingWallFunction
#                walls, fixedValue adjoint walls, adjointOutletNuaTildaFlux),
#                the advectionDiffusion wall distance and the porosity on
#                U nuTilda yWall Ua nuaTilda da (distance sensitivities from
#                the adjoint eikonal equation)
#   saMass2D     sa2D with a second adjoint solver on the same primal (the
#                flowRatePartition constraint of darcyBP2D): one adjoint
#                Spalart-Allmaras model and eikonal equation per solver
#   levelSet2D   nullSpace2D as a level-set design (wall-distance start,
#                Helmholtz-filtered aTilda, signed distances from its zero
#                iso-surface, sigmoidalHeaviside) updated by MMA, with a
#                stepRamp volume target
#   reEval2D     nullSpace2D's flow re-evaluated without design variables
#                (the reEval tutorials' singleRun: an inactive adjoint
#                solver with computeSensitivities false, a v2412 controlDict
#                banner, the U solver in the old "U PBiCGStab { ... };" form
#                and a dynamicMeshDict nothing reads); compares p, phi, the
#                unsolved pa and the objectives
# Further: serial, 3 optimisation cycles, linear solvers tightened to
# tolerance 1e-15, relTol 0 (maxIter 5000).
# Compared within 1e-8 of each file's largest value: the objective files, the
# last cycle's design variables (uniform/topOVars), beta, update method state
# and every adjoint solver's sensitivities, and the last interface surface
# (each face's points and zone from the .vtp, each polygon read from its
# smallest point without repeats; each solid's count of non-degenerate facets
# and vertices from the .stl);
# number layout must match.
# Must-fail controls: nullSpace2D with maxInitChange 1e-3 relative larger,
# isqp2D with the penalty c 1% larger, sa2D without the porosity term of
# the adjoint eikonal equation, levelSet2D with a 1% wider Heaviside
# band, and reEval2D with its adjoint solver active, must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the meshes are still made by the given VelaCFD build).
#
# Usage: tests/adjoint/adjoint_v2412_topology_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "adjoint_v2412_topology_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_v2412_topology_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412Topology"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
# Multicolour DIC/DILU (VELA_NATURAL_DIC=0) is pinned here; a caller can
# still set it. v2412's cut-face points are ordered by their angle about
# the face centre and merged only with the previous point, so a point at
# +-pi is kept twice when round-off puts its copies at both ends; on
# nullSpace2D one interface face does so with the natural order's
# round-off (1e-12 in beta), which adds one STL facet. OpenFOAM's own
# result depends on its round-off the same way.
: "${VELA_NATURAL_DIC:=0}"
export VELA_NATURAL_DIC
echo "== work dir: $WORK"

# write <case> <name>: the case directory (mesh, fields, dictionaries).
write() {
    python3 - "$1" "$2" <<'PY'
import os, sys
case, name = sys.argv[1], sys.argv[2]
# The ISQP cases reuse a nullSpace case with another update method.
isqp = {'isqp2D': 'nullSpace2D', 'isqpBP2D': 'darcyBP2D'}
update = name in isqp
sa = name in ('sa2D', 'saMass2D')
# A level-set design updated by MMA.
ls = name == 'levelSet2D'
# reEval: the flow through a final design (no design variables) with an
# inactive adjoint solver that computes no sensitivities.
reev = name == 'reEval2D'
# Two adjoint solvers on one primal: the losses and a flow-split constraint.
mass = isqp.get(name, name) in ('darcyBP2D', 'saMass2D')
name = isqp.get(name, 'nullSpace2D' if sa or ls or reev else name)
threeD = name == 'box3D'

def header(cls, obj, loc=None):
    l = f'    location    "{loc}";\n' if loc else ''
    return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
            f'    class       {cls};\n{l}    object      {obj};\n}}\n\n')

def put(path, cls, text, loc=None):
    p = os.path.join(case, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, 'w').write(header(cls, os.path.basename(path), loc) + text)

# Blocks on a grid of x, y (and z) breaks; every boundary face of a block is
# given to a patch by patchOf(axis, side, i, j, k) or left to the walls.
xs, nx = [0, 0.2, 0.8, 1.0], [5, 15, 5]
ys, ny = [0, 0.2, 0.4, 0.6, 1.0], [5, 5, 5, 10]
if threeD:
    xs, nx = [0, 0.2, 0.8, 1.0], [2, 6, 2]
    ys, ny = [0, 0.2, 0.4, 0.6, 1.0], [2, 2, 2, 4]
    zs, nz = [0, 0.3, 0.5], [3, 2]
else:
    zs, nz = [0, 0.04], [1]

def patchOf(axis, side, i, j, k):
    if axis == 0 and side == 0 and j == 2 and k == 0:
        return 'inlet'
    if axis == 0 and side == 1 and j == 0 and k == 0:
        return 'outlet1'
    if axis == 1 and side == 1 and i == 2 and k == 0:
        return 'outlet2'
    if axis == 2:
        return ('symmetry' if side == 1 else 'walls') if threeD else 'frontBack'
    return 'walls'

NX, NY, NZ = len(xs), len(ys), len(zs)
vid = lambda i, j, k: i + NX * (j + NY * k)
verts = [(xs[i], ys[j], zs[k]) for k in range(NZ) for j in range(NY) for i in range(NX)]
blocks, faces = [], {}
for k in range(NZ - 1):
    for j in range(NY - 1):
        for i in range(NX - 1):
            v = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                 vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
            blocks.append(f'    hex ({" ".join(map(str, v))}) ({nx[i]} {ny[j]} {nz[k]}) simpleGrading (1 1 1)')
            quads = {(0, 0): (v[0], v[4], v[7], v[3]), (0, 1): (v[1], v[2], v[6], v[5]),
                     (1, 0): (v[0], v[1], v[5], v[4]), (1, 1): (v[3], v[7], v[6], v[2]),
                     (2, 0): (v[0], v[3], v[2], v[1]), (2, 1): (v[4], v[5], v[6], v[7])}
            idx = (i, j, k)
            last = (NX - 2, NY - 2, NZ - 2)
            for (axis, side), q in quads.items():
                if idx[axis] == (0 if side == 0 else last[axis]):
                    faces.setdefault(patchOf(axis, side, i, j, k), []).append(q)
types = {'inlet': 'patch', 'outlet1': 'patch', 'outlet2': 'patch', 'walls': 'wall',
         'frontBack': 'empty', 'symmetry': 'symmetry'}
bnd = ''
for p in ('inlet', 'outlet1', 'outlet2', 'walls', 'frontBack', 'symmetry'):
    if p in faces:
        fl = '\n'.join(f'            ({" ".join(map(str, q))})' for q in faces[p])
        bnd += f'    {p}\n    {{\n        type {types[p]};\n        faces\n        (\n{fl}\n        );\n    }}\n'
put('system/blockMeshDict', 'dictionary',
    'scale 1;\n\nvertices\n(\n' + '\n'.join(f'    ({x:g} {y:g} {z:g})' for x, y, z in verts) +
    '\n);\n\nblocks\n(\n' + '\n'.join(blocks) + '\n);\n\nboundary\n(\n' + bnd + ');\n')

# Entrance cells kept fluid (fixedZeroPorousZones) and the design space.
eps = 1e-6
zmax = zs[-1] + eps
sets = {'inletEntrance': ((-eps, 0.4 - eps), (0.2 + eps, 0.6 + eps)),
        'outlet1Entrance': ((0.8 - eps, -eps), (1 + eps, 0.2 + eps)),
        'outlet2Entrance': ((0.8 - eps, 0.6 - eps), (1 + eps, 1 + eps))}
acts = ''
for s, ((x0, y0), (x1, y1)) in sets.items():
    z1 = 0.3 + eps if threeD else zmax
    acts += (f'    {{\n        name {s};\n        type cellSet;\n        action new;\n        source boxToCell;\n'
             f'        box ({x0:g} {y0:g} {-eps:g}) ({x1:g} {y1:g} {z1:g});\n    }}\n')
put('system/topoSetDict', 'dictionary', 'actions\n(\n' + acts + ');\n')

put('system/controlDict', 'dictionary',
    'application adjointOptimisationFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\n'
    'endTime 3;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\npurgeWrite 0;\n'
    f'writeFormat {"binary" if name == "darcyBP2D" else "ascii"};\nwritePrecision 6;\n'
    'writeCompression off;\ntimeFormat general;\ntimePrecision 6;\nrunTimeModifiable false;\n')
put('system/fvSchemes', 'dictionary',
    'ddtSchemes { default steadyState; }\n'
    'gradSchemes { default Gauss linear; gradConv cellLimited Gauss linear 1; }\n'
    'divSchemes\n{\n    default Gauss linear;\n    div(phi,U) bounded Gauss linearUpwind gradConv;\n'
    '    "div\\(-phi,Ua.*\\)" bounded Gauss linearUpwind gradConv;\n' +
    ('    div(phi,nuTilda) bounded Gauss linearUpwind gradConv;\n'
     '    div(-phi,nuaTilda) bounded Gauss linearUpwind gradConv;\n'
     '    div(yPhi,yWall) Gauss linearUpwind gradConv;\n'
     '    div(-yPhi,da) Gauss linearUpwind gradConv;\n'
     if sa else '') + '}\n'
    'interpolationSchemes { default linear; }\nlaplacianSchemes { default Gauss linear corrected; }\n'
    'snGradSchemes { default corrected; }\n' +
    ('wallDist\n{\n    method advectionDiffusion;\n    advectionDiffusionCoeffs\n    {\n'
     '        method meshWave;\n        tolerance 1e-6;\n        maxIter 1000;\n        epsilon 0.1;\n    }\n}\n'
     if sa else ''))
put('system/fvSolution', 'dictionary',
    'solvers\n{\n    "p|pa.*|bTilda"\n    {\n        solver PCG;\n        preconditioner DIC;\n'
    '        tolerance 1e-15;\n        relTol 0;\n        maxIter 5000;\n    }\n'
    '    "U|Ua.*|nuTilda|nuaTilda.*|yWall|da.*"\n    {\n        solver PBiCGStab;\n        preconditioner DILU;\n'
    '        tolerance 1e-15;\n        relTol 0;\n        maxIter 5000;\n    }\n}\n\n'
    'SIMPLE { nNonOrthogonalCorrectors 0; }\n\n'
    'relaxationFactors\n{\n    fields { p 0.3; "pa.*" 0.2; }\n    equations { U 0.7; "Ua.*" 0.5;' +
    (' nuTilda 0.3; "nuaTilda.*" 0.3; yWall 0.7; "da.*" 0.7;' if sa else '') + ' }\n}\n')
names = ('(U nuTilda yWall Uaas1 nuaTildaas1 daas1 Uamass nuaTildamass damass)' if sa and mass else
         '(U Uaas1 Uamass)' if mass else '(U nuTilda yWall Ua nuaTilda da)' if sa else '(U Ua)')
fn = 'function BorrvallPetersson;\n    b 100;' if name == 'darcyBP2D' else 'function linear;'
put('system/fvOptions', 'dictionary',
    f'momSource\n{{\n    type topOSource;\n    names {names};\n    {fn}\n    interpolationField beta;\n}}\n')
put('constant/transportProperties', 'dictionary', f'transportModel Newtonian;\nnu {"1e-4" if sa else "0.01"};\n')
put('constant/turbulenceProperties', 'dictionary',
    'simulationType RAS;\nRAS { RASModel SpalartAllmaras; turbulence on; printCoeffs off; }\n' if sa
    else 'simulationType laminar;\n')
put('constant/adjointRASProperties', 'dictionary',
    f'adjointRASModel {"adjointSpalartAllmaras" if sa else "adjointLaminar"};\nadjointTurbulence on;\nprintCoeffs off;\n')

consistent = 'consistent true;\n' if name != 'nullSpace2D' else ''
def controls(f):
    return (f'solutionControls\n{{\n    nIters 60;\n    {consistent}    residualControl {{ "{f}.*" 1e-12; }}\n}}\n')
def adjointSolver(sname, objectives, constraint=False):
    c = 'isConstraint true;\n' if constraint else ''
    return (f'{sname}\n{{\n    active true;\n    type incompressible;\n    solver adjointSimple;\n    {c}'
            f'    objectives\n    {{\n        type incompressible;\n        objectiveNames\n        {{\n'
            f'{objectives}        }}\n    }}\n    ATCModel {{ ATCModel standard; }}\n'
            + controls('pa').replace('"pa.*" 1e-12;', '"pa.*" 1e-12; "Ua.*" 1e-12;' +
                                     (' "nuaTilda.*" 1e-12;' if sa else '')) + '}\n')
patches = '(inlet "outlet.*")'
losses = f'            losses {{ weight 1; type PtLosses; patches {patches}; normalise true; }}\n'
if name == 'box3D':
    losses += ('            uniformity { weight 0; type uniformityPatch; patches (outlet1 outlet2); }\n'
               '            mass { weight 0; type flowRatePartition; inletPatches (inlet); '
               'outletPatches (outlet1 outlet2); targetFractions (0.5 0.5); }\n')
solvers = adjointSolver('as1', losses)
if mass:
    solvers += adjointSolver('mass', '            mass { weight 1; type flowRatePartition; inletPatches (inlet); '
                             'outletPatches (outlet1 outlet2); targetFractions (0.3 0.7); target 1e-5; '
                             'normalise true; }\n', True)
percentage = {'nullSpace2D': 0.45, 'darcyBP2D': 0.4, 'box3D': 0.2}[name]
vpct = (f'{{ type scale; scale {{ type stepRamp; start 0; duration 3; interval 1; }} '
        f'value {{ type constant; value constant {percentage}; }} }}' if ls else percentage)
solvers += ('vol\n{\n    active true;\n    type null;\n    isConstraint true;\n    objectives\n    {\n'
            '        type geometric;\n        objectiveNames\n        {\n'
            f'            vol {{ weight 1; type topOVolume; percentage {vpct}; }}\n        }}\n    }}\n}}\n')
indent = lambda t, n: ''.join(' ' * n + l if l.strip() else l for l in t.splitlines(True))
reg = ('regularise true;\n    growFromWalls true;\n    ' +
       ('radius 0.08;' if name == 'box3D' else 'meanRadiusMult 10;') + '\n    function tanh;\n    b 20;\n')
beta = ('betaMax 2500;\n' if name == 'nullSpace2D' else 'betaMaxType Darcy;\nDarcyCoeffs { inletPatches (inlet); }\n')
fixed = '' if name == 'box3D' else 'fixedZeroPorousZones (inletEntrance outlet1Entrance outlet2Entrance);\n'
strict = 'strictMaxDVChange true;\n' if name == 'darcyBP2D' else ''
if not update:
    isqpKeys = strict
elif name == 'nullSpace2D':
    isqpKeys = 'preconditioner diag;\nincludeExtraVars true;\nc 2;\n'
else:
    isqpKeys = 'preconditioner ShermanMorrison;\nincludeExtraVars true;\n'
# levelSet2D: the level set starts as the wall distance; sigmoidal
# Heaviside over one mean cell width.
lsDesign = indent('type levelSet;\nsensitivityType topO;\n' + fixed +
                  'regularisation\n{\n    regularise true;\n    meanRadiusMult 5;\n}\n'
                  'interpolation\n{\n    function sigmoidalHeaviside;\n    meanRadiusMult 1;\n}\n'
                  'initialisation\n{\n    method meshWave;\n}\nbetaMax 2500;\n', 8)
put('system/optimisationDict', 'dictionary',
    'optimisationManager steadyOptimisation;\n\nprimalSolvers\n{\n    op1\n    {\n        active true;\n'
    '        type incompressible;\n        solver simple;\n' +
    indent(controls('p').replace('"p.*" 1e-12;', '"p.*" 1e-12; "U.*" 1e-12;' +
                                 (' "nuTilda.*" 1e-12;' if sa else '')), 8) + '    }\n}\n\n'
    'adjointManagers\n{\n    adjManager1\n    {\n        primalSolver op1;\n        adjointSolvers\n        {\n' +
    indent(solvers, 12) + '        }\n    }\n}\n\n'
    'optimisation\n{\n    designVariables\n    {\n' + (lsDesign if ls else
    '        type topO;\n        sensitivityType topO;\n' +
    indent(fixed + 'regularisation\n{\n    ' + reg + '}\n' + beta + 'maxInitChange 0.2;\n', 8)) + '    }\n'
    '    updateMethod\n    {\n        method ' + ('MMA' if ls else 'ISQP' if update else 'nullSpace') + ';\n' +
    indent('eta 1;\n' if ls else isqpKeys, 8) + '    }\n}\n')

# Fields.
uas = ['Uaas1', 'Uamass'] if name == 'darcyBP2D' else ['Ua']
pas = ['paas1', 'pamass'] if name == 'darcyBP2D' else ['pa']
empty = 'symmetry' if threeD else 'frontBack'
ctype = 'symmetry' if threeD else 'empty'
outflux = 'adjointOutletVelocityFlux' if threeD else 'adjointOutletVelocity'
def field(cls, dims, internal, entries):
    b = ''.join(f'    {p}\n    {{\n' + ''.join(f'        {l}\n' for l in e) + '    }\n' for p, e in entries)
    b += f'    {empty}\n    {{\n        type {ctype};\n    }}\n'
    return f'dimensions {dims};\n\ninternalField uniform {internal};\n\nboundaryField\n{{\n{b}}}\n'
vel, pre = '[0 1 -1 0 0 0 0]', '[0 2 -2 0 0 0 0]'
put('0/U', 'volVectorField', field('', vel, '(0 0 0)', [
    ('inlet', ['type fixedValue;', 'value uniform (1 0 0);']),
    ('"outlet.*"', ['type zeroGradient;']),
    ('walls', ['type fixedValue;', 'value uniform (0 0 0);'])]), '0')
put('0/p', 'volScalarField', field('', pre, '0', [
    ('inlet', ['type zeroGradient;']),
    ('"outlet.*"', ['type fixedValue;', 'value uniform 0;']),
    ('walls', ['type zeroGradient;'])]), '0')
for ua in uas:
    put('0/' + ua, 'volVectorField', field('', vel, '(0 0 0)', [
        ('inlet', ['type adjointInletVelocity;', 'value uniform (0 0 0);']),
        ('"outlet.*"', [f'type {"adjointOutletVelocityFlux" if sa else outflux};', 'value uniform (0 0 0);']),
        ('walls', ['type fixedValue;' if sa else 'type adjointWallVelocity;', 'value uniform (0 0 0);'])]), '0')
if sa:
    visc = '[0 2 -1 0 0 0 0]'
    put('0/nuTilda', 'volScalarField', field('', visc, '1e-4', [
        ('inlet', ['type fixedValue;', 'value uniform 1e-4;']),
        ('"outlet.*"', ['type zeroGradient;']),
        ('walls', ['type fixedValue;', 'value uniform 0;'])]), '0')
    put('0/nut', 'volScalarField', field('', visc, '1e-4', [
        ('inlet', ['type fixedValue;', 'value uniform 1e-4;']),
        ('"outlet.*"', ['type zeroGradient;']),
        ('walls', ['type nutUSpaldingWallFunction;', 'value uniform 0;'])]), '0')
    put('0/nuaTilda', 'volScalarField', field('', '[0 0 -1 0 0 0 0]', '0', [
        ('inlet', ['type adjointInletNuaTilda;', 'value uniform 0;']),
        ('"outlet.*"', ['type adjointOutletNuaTildaFlux;', 'value uniform 0;']),
        ('walls', ['type fixedValue;', 'value uniform 0;'])]), '0')
for pa in pas:
    put('0/' + pa, 'volScalarField', field('', pre, '0', [
        ('inlet', ['type zeroGradient;']),
        ('"outlet.*"', ['type adjointOutletPressure;', 'value uniform 0;']),
        ('walls', ['type zeroGradient;'])]), '0')
if reev:
    os.remove(os.path.join(case, 'system/fvOptions'))
    put('system/optimisationDict', 'dictionary',
        'optimisationManager singleRun;\n\nprimalSolvers\n{\n    op1\n    {\n        active true;\n'
        '        type incompressible;\n        solver simple;\n' +
        indent(controls('p').replace('"p.*" 1e-12;', '"p.*" 1e-12; "U.*" 1e-12;'), 8) + '    }\n}\n\n'
        'adjointManagers\n{\n    adjManager1\n    {\n        primalSolver op1;\n        adjointSolvers\n        {\n' +
        indent(adjointSolver('as1', losses).replace('active true;', 'active false;\n    computeSensitivities false;'),
               12) + '        }\n    }\n}\n')
    # As in the tutorials' reEval cases: the U solver written the old way
    # ("<field> <solver> { <controls> };") and a dynamicMeshDict that
    # adjointOptimisationFoam never reads (its mesh is static).
    p = os.path.join(case, 'system/fvSolution')
    t = open(p).read()
    old = '"U|Ua.*|nuTilda|nuaTilda.*|yWall|da.*"\n    {\n        solver PBiCGStab;\n'
    assert old in t
    t = t.replace(old, '"U|Ua.*|nuTilda|nuaTilda.*|yWall|da.*" PBiCGStab\n    {\n', 1)
    t = t.replace('maxIter 5000;\n    }\n}\n', 'maxIter 5000;\n    };\n}\n', 1)
    open(p, 'w').write(t)
    put('constant/dynamicMeshDict', 'dictionary',
        'dynamicFvMesh dynamicRefineFvMesh;\n\ndynamicRefineFvMeshCoeffs\n{\n    refineInterval 1;\n'
        '    field beta;\n    lowerRefineLevel 0.5;\n    upperRefineLevel 2;\n    unrefineLevel -1;\n'
        '    nBufferLayers 1;\n    maxRefinement 1;\n    maxCells 100000;\n'
        '    correctFluxes ((phi none));\n    dumpLevel false;\n}\n')
    # A v2412 case is told by its controlDict banner.
    p = os.path.join(case, 'system/controlDict')
    t = open(p).read().replace('endTime 3;', 'endTime 60;').replace('writeInterval 1;', 'writeInterval 60;')
    open(p, 'w').write('/*---*\\\n| Version:  v2412 |\n\\*---*/\n' + t)
PY
}

prepare() {
    local n=$1 c=$2
    rm -rf "${c:?}"
    mkdir -p "$c"
    write "$c" "$n"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" setsToZones -noFlipMap > log.setsToZones 2>&1) || { echo "meshing failed in $c"; exit 1; }
}

# extract <case> <out>: the compared results, as text.
extract() {
    python3 - "$1" "$2" <<'PY'
import base64, gzip, os, re, shutil, struct, sys
case, out = sys.argv[1], sys.argv[2]
shutil.rmtree(out, ignore_errors=True)
os.makedirs(out)
times = sorted((d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d)), key=float)
last = times[-1]

def raw(path):
    return open(path, 'rb').read() if os.path.exists(path) else gzip.open(path + '.gz').read()

def lists(path):
    """Every 'key [nonuniform List<scalar>] N ( ... )' list of a file, ascii or binary, as text."""
    b = raw(path)
    binary = re.search(rb'format\s+binary', b[:2000]) is not None
    res, pos = [], 0
    pat = re.compile(rb'(\w+)\s+(?:nonuniform\s+List<scalar>\s*)?(\d+)\s*\(')
    while True:
        m = pat.search(b, pos)
        if not m:
            break
        key, n = m.group(1).decode(), int(m.group(2))
        if binary and n > 0:
            vals = struct.unpack(f'<{n}d', b[m.end():m.end() + 8 * n])
            pos = m.end() + 8 * n + 1
        else:
            e = b.index(b')', m.end())
            vals = [float(x) for x in b[m.end():e].split()]
            pos = e + 1
        if len(vals) == n:
            res.append(f'{key} {n} (' + ' '.join(repr(float(v)) for v in vals) + ')')
    return res

od = os.path.join(case, 'optimisation', 'objective', '0')
for f in sorted(os.listdir(od)):
    shutil.copy(os.path.join(od, f), os.path.join(out, 'objective_' + f))
u = os.path.join(case, last, 'uniform')
design = os.path.exists(os.path.join(u, 'topOVars'))
if design:
    open(os.path.join(out, 'topOVars'), 'w').write('\n'.join(lists(os.path.join(u, 'topOVars'))) + '\n')
    um = raw(os.path.join(u, 'updateMethodDict')).decode('latin-1')
    um = um.split('// * * *', 1)[-1]
    keep = [m.group(0) for m in re.finditer(r'^\s*(\w+)\s+[-0-9.eE+]+;', um, re.M)]
    open(os.path.join(out, 'updateMethod'), 'w').write('\n'.join(k.strip() for k in keep) + '\n')
else:
    # No design: the flow and the (unsolved) adjoint pressure.
    for f in ('p', 'phi', 'pa'):
        open(os.path.join(out, f), 'w').write('\n'.join(lists(os.path.join(case, last, f))) + '\n')
sd = os.path.join(u, 'solvers')
for f in sorted(x.removesuffix('.gz') for x in os.listdir(sd)):
    s = [l for l in lists(os.path.join(sd, f)) if l.startswith('sensitivities')]
    if s:
        open(os.path.join(out, 'solver_' + f), 'w').write(s[0] + '\n')
if design:
    beta = lists(os.path.join(case, last, 'beta'))
    open(os.path.join(out, 'beta'), 'w').write(beta[0] + '\n')
iso = os.path.join(case, 'optimisation', 'topOIsoSurfaces', 'topOIsoSurface' + last)
if os.path.exists(iso + '.vtp'):
    # Each face as its points, starting from its smallest point: where a
    # polygon starts comes from an angle sort in which a 2-D face has a
    # point at exactly +-pi, decided by round-off.
    t = open(iso + '.vtp').read()
    arr = {}
    for m in re.finditer(r"<DataArray type='(\w+)' Name='(\w+)'[^>]*>\s*(\S+)\s*</DataArray>", t):
        typ, nm, data = m.groups()
        raw = base64.b64decode(data)[8:]
        arr[nm] = struct.unpack(f'<{len(raw) // 4}{"f" if typ == "Float32" else "i"}', raw)
    pts = [tuple(arr['Points'][3 * i:3 * i + 3]) for i in range(len(arr['Points']) // 3)]
    res = [re.search(r'<Piece[^>]*>', t).group(0)]
    start = 0
    for f, (end, zone) in enumerate(zip(arr['offsets'], arr['zoneIds'])):
        fp = [pts[i] for i in arr['connectivity'][start:end]]
        # The +-pi tie can also keep a point twice (once at each end).
        fp = [q for i, q in enumerate(fp) if q != fp[i - 1]] or fp
        k = fp.index(min(fp))
        fp = fp[k:] + fp[:k]
        res.append(f'face {zone} ' + ' '.join(f'({x!r} {y!r} {z!r})' for x, y, z in fp))
        start = end
    open(os.path.join(out, 'isoSurface_vtp'), 'w').write('\n'.join(res) + '\n')
    # Per solid: its count of facets with three distinct vertices (a point
    # kept twice adds a degenerate one) and its vertices.
    res, verts, n, fv = [], set(), 0, []
    for l in open(iso + '.stl'):
        w = l.split()
        if w[0] == 'solid':
            verts, n = set(), 0
        elif w[0] == 'endfacet':
            n += len(set(fv)) == 3
            fv = []
        elif w[0] == 'vertex':
            fv.append(tuple(float(x) for x in w[1:]))
            verts.add(fv[-1])
        elif w[0] == 'endsolid':
            res.append(f'{w[1]} {n} ' + ' '.join(f'({x!r} {y!r} {z!r})' for x, y, z in sorted(verts)))
    open(os.path.join(out, 'isoSurface_stl'), 'w').write('\n'.join(res) + '\n')
PY
}

# compare <reference dir> <extracted dir> <tolerance> [<file>=<tolerance> ...]
compare() {
    python3 - "$@" <<'PY'
import os, re, sys
ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
tols = {k: float(v) for k, v in (a.split('=') for a in sys.argv[4:])}
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    if not os.path.exists(os.path.join(got, f)) or not os.path.exists(os.path.join(ref, f)):
        print(f'  {f}: {"missing" if os.path.exists(os.path.join(ref, f)) else "not in the reference"}')
        ok = False
        continue
    a, b = open(os.path.join(ref, f)).read(), open(os.path.join(got, f)).read()
    la, lb = re.sub(num, 'N', a).split(), re.sub(num, 'N', b).split()
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    if la != lb or len(na) != len(nb):
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    scale = max((abs(x) for x in na), default=0) or 1
    d = max((abs(x - y) for x, y in zip(na, nb)), default=0)
    good = d <= tols.get(f, tol) * scale
    ok &= good
    print(f'  {f}: max |diff| / max |ref| = {d / scale:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

CASES=${VELA_TOPO_CASES:-"nullSpace2D darcyBP2D box3D isqp2D isqpBP2D sa2D saMass2D levelSet2D reEval2D"}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for n in $CASES; do
        prepare "$n" "$WORK/of_$n"
        (cd "$WORK/of_$n" && adjointOptimisationFoam > log.run 2>&1) || { echo "run failed in $WORK/of_$n"; exit 1; }
        extract "$WORK/of_$n" "$DATA/$n"
        echo "== reference written: $DATA/$n"
    done
    exit 0
fi

vela() { OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict -case .; }

fail=0
for n in $CASES; do
    echo "== $n"
    prepare "$n" "$WORK/$n"
    (cd "$WORK/$n" && vela > log.run 2>&1) || { echo "vela failed in $WORK/$n"; tail -20 "$WORK/$n/log.run"; exit 1; }
    extract "$WORK/$n" "$WORK/$n.out"
    # saMass2D: the losses sensitivities agree within 2e-9 at full precision;
    # their 6 written digits round apart by up to 2e-7.
    compare "$DATA/$n" "$WORK/$n.out" 1e-8 $([ "$n" = saMass2D ] && echo solver_as1=1e-6) || fail=1
done

echo "== must-fail control: nullSpace2D with maxInitChange 1e-3 relative larger"
c="$WORK/control_step"
prepare nullSpace2D "$c"
sed -i 's/maxInitChange 0.2;/maxInitChange 0.2002;/' "$c/system/optimisationDict"
grep -q "maxInitChange 0.2002;" "$c/system/optimisationDict"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/nullSpace2D" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: isqp2D with c 2.02"
c="$WORK/control_isqp"
prepare isqp2D "$c"
sed -i 's/^\( *\)c 2;/\1c 2.02;/' "$c/system/optimisationDict"
grep -q "c 2.02;" "$c/system/optimisationDict"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/isqp2D" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: sa2D without the porosity of the adjoint eikonal equation (da)"
c="$WORK/control_da"
prepare sa2D "$c"
sed -i 's/ nuaTilda da)/ nuaTilda)/' "$c/system/fvOptions"
grep -q "nuaTilda);" "$c/system/fvOptions"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/sa2D" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: levelSet2D with a Heaviside band 1% wider"
c="$WORK/control_band"
prepare levelSet2D "$c"
python3 - "$c/system/optimisationDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s2 = re.sub(r'(function sigmoidalHeaviside;\s*meanRadiusMult) 1;', r'\1 1.01;', s)
assert s2 != s
open(p, 'w').write(s2)
PY
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/levelSet2D" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: reEval2D with its adjoint solver active"
c="$WORK/control_active"
prepare reEval2D "$c"
sed -i 's/active false;/active true;/' "$c/system/optimisationDict"
grep -q "active true;" "$c/system/optimisationDict"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/reEval2D" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "adjoint_v2412_topology_validation: PASS" || { echo "adjoint_v2412_topology_validation: FAIL"; exit 1; }
