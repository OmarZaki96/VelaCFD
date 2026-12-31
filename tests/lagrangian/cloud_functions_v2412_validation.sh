#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 cloud functions particlePostProcessing,
# ReynoldsNumber and WeberNumber, and of surfaceFieldValue over several
# patches (`names`). OpenFOAM v1912, which CI installs, has none of them, so
# the results are compared with a reference that OpenFOAM v2412's
# icoUncoupledKinematicParcelFoam computed for the same case, stored in
# tests/lagrangian/data/cloudFunctionsV2412.
#
# Case: a 0.2 x 0.04 x 0.02 m channel (20 x 6 x 3 cells) with a fixed
# carrier (U 1.5 m/s, nu 1.5e-5, rhoInf 1.2); 25 parcels of 0.5 mm, density
# 964, placed by manualInjection with (0.5 0.8 0) m/s, sphere drag and
# gravity, rebounding walls (e 0.9, mu 0.1), no collision model (the solver's
# cloud is a CollidingCloud); 150 steps of 2 ms, written every 50.
# Compared: every particlePostProcessing file (outlet and walls, 12-digit
# records, scientific times), the Re and We parcel fields, the parcel
# velocities, and the surfaceFieldValue file of an areaAverage over
# `names (inlet "out.*")`, each number within 1e-10 of the reference
# (relative; absolute below 1e-14).
# Also two cloudInfo objects with a v2412 `selection` (all/subset/subtract/
# ignore on d and |U|; stride/use with an or-test on origId/invert), whose
# totals are then summed over the chosen parcels.
# v2412 facts: Re and We of every parcel use the carrier values the
# evolve's trackingData holds at its end (those of the last parcel moved),
# not the parcel's own.
#
# The same case with pairCollision (DEM walls, no patch interaction) checks
# that Re and We take the carrier values of the last parcel moved in the last
# move-collide sub-cycle (no particlePostProcessing; reference
# data/cloudFunctionsV2412Colliding). The collisions' round-off grows over
# the ~400 sub-cycles per step, so this case is compared within 1e-7
# (relative; numbers below 1e-3 compared to 1e-3).
#
# The first case also has v2412's patchInteractionFields (resetMode
# writeTime and none: the parcels' mass and number hitting each boundary
# face), particleHistogram (the walls' and outlet's hits binned by
# diameter) and particleZoneInfo (the parcels that moved in cellZone
# midZone: particles.dat, the decoded zoneParticles.vtp arrays and the
# state in kinematicCloudOutputProperties).
#
# Must-fail control: WeberNumber with sigma 1% larger must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh is made by the given VelaCFD build in both runs).
#
# Usage: tests/lagrangian/cloud_functions_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "cloud_functions_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cloud_functions_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/cloudFunctionsV2412"
REFC="$HERE/data/cloudFunctionsV2412Colliding"
REFP="$HERE/data/cloudFunctionsV2412Parallel"
TOL=${VELA_CF_TOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

makeCase() {  # dir [sigma] [colliding]
    python3 - "$1" "${2:-0.07}" "${3:-0}" <<'PY'
import os, sys
case, sigma, colliding = sys.argv[1], sys.argv[2], sys.argv[3] == '1'
collision = '''    patchInteractionModel none;
    collisionModel pairCollision;
    pairCollisionCoeffs
    {
        maxInteractionDistance 0.001;
        writeReferredParticleCloud no;
        pairModel pairSpringSliderDashpot;
        pairSpringSliderDashpotCoeffs
        {
            useEquivalentSize no;
            alpha 0.12;
            b 1.5;
            mu 0.52;
            cohesionEnergyDensity 0;
            collisionResolutionSteps 12;
        }
        wallModel wallLocalSpringSliderDashpot;
        wallLocalSpringSliderDashpotCoeffs
        {
            useEquivalentSize no;
            collisionResolutionSteps 12;
            walls { youngsModulus 1e6; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.43; cohesionEnergyDensity 0; }
        }
    }
''' if colliding else '''    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0.9; mu 0.1; }
    collisionModel none;
'''
def put(path, cls, obj, body, loc=None):
    p = os.path.join(case, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    l = f'    location    "{loc}";\n' if loc else ''
    open(p, 'w').write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
                       f'    class       {cls};\n{l}    object      {obj};\n}}\n\n' + body)
put('system/blockMeshDict', 'dictionary', 'blockMeshDict',
    'convertToMeters 1;\nvertices\n(\n (0 0 0) (0.2 0 0) (0.2 0.04 0) (0 0.04 0)\n'
    ' (0 0 0.02) (0.2 0 0.02) (0.2 0.04 0.02) (0 0.04 0.02)\n);\n'
    'blocks ( hex (0 1 2 3 4 5 6 7) (20 6 3) simpleGrading (1 1 1) );\n'
    'boundary\n(\n inlet { type patch; faces ((0 4 7 3)); }\n outlet { type patch; faces ((1 2 6 5)); }\n'
    ' walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n);\n')
put('system/controlDict', 'dictionary', 'controlDict',
    'application icoUncoupledKinematicParcelFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n'
    'endTime 0.3;\ndeltaT 0.002;\nwriteControl timeStep;\nwriteInterval 50;\npurgeWrite 0;\nwriteFormat ascii;\n'
    'writePrecision 12;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\nrunTimeModifiable no;\n'
    'functions\n{\n    avgEnds\n    {\n        type surfaceFieldValue;\n        libs (fieldFunctionObjects);\n'
    '        writeControl timeStep;\n        writeInterval 50;\n        log no;\n        writeFields off;\n'
    '        regionType patch;\n        names (inlet "out.*");\n        operation areaAverage;\n'
    '        fields (U);\n    }\n'
    '    ciSel\n    {\n        type cloudInfo;\n        libs (lagrangianFunctionObjects);\n'
    '        clouds (kinematicCloud);\n        writeControl timeStep;\n        writeInterval 10;\n'
    '        selection\n        {\n            all { action all; }\n'
    '            dRange { action subset; source field; field d; accept (greater 4e-4) and (lessEq 6e-4); }\n'
    '            slow { action subtract; source field; field U; accept (less 0.8); }\n'
    '            ign { action ignore; }\n        }\n    }\n'
    '    ciStride\n    {\n        type cloudInfo;\n        libs (lagrangianFunctionObjects);\n'
    '        clouds (kinematicCloud);\n        writeControl timeStep;\n        writeInterval 10;\n'
    '        selection\n        {\n            s { action add; source stride; stride 3; }\n'
    '            o { action use; source field; field origId; accept (greater 4) or (less 2); }\n'
    '            inv { action invert; }\n        }\n    }\n}\n')
put('system/fvSchemes', 'dictionary', 'fvSchemes',
    'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\n'
    'laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n'
    'snGradSchemes { default corrected; }\n')
put('system/fvSolution', 'dictionary', 'fvSolution', 'solvers {}\nPIMPLE {}\n')
put('constant/transportProperties', 'dictionary', 'transportProperties',
    'transportModel Newtonian;\nrhoInf 1.2;\nnu 1.5e-05;\n')
put('constant/turbulenceProperties', 'dictionary', 'turbulenceProperties', 'simulationType laminar;\n')
put('constant/g', 'uniformDimensionedVectorField', 'g', 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n',
    'constant')
put('0/U', 'volVectorField', 'U', 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1.5 0.1 0);\n'
    'boundaryField\n{\n    inlet { type fixedValue; value uniform (1.5 0 0); }\n'
    '    outlet { type zeroGradient; }\n    walls { type noSlip; }\n}\n', '0')
pos = ''.join(f' ({0.01 + 0.012 * (i % 5):.4f} {0.005 + 0.006 * (i // 5):.4f} {0.004 + 0.003 * (i % 4):.4f})\n'
              for i in range(25))
put('constant/kinematicCloudPositions', 'vectorField', 'kinematicCloudPositions', f'25\n(\n{pos})\n', 'constant')
put('constant/kinematicCloudProperties', 'dictionary', 'kinematicCloudProperties', '''solution
{
    active true;
    coupled false;
    transient yes;
    cellValueSourceCorrection off;
    maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 964;''' + (' youngsModulus 6e5; poissonsRatio 0.35;' if colliding else '') + ''' }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type manualInjection;
            massTotal 0;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0;
            positionsFile "kinematicCloudPositions";
            U0 (0.5 0.8 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0005; } }
        }
    }
    dispersionModel none;
''' + collision + '''    surfaceFilmModel none;
    stochasticCollisionModel none;
}
cloudFunctions
{
''' + ('' if colliding else '    particlePostProcessing1 { type particlePostProcessing; maxStoredParcels 20; patches (outlet walls); }\n'
       '    interactions1 { type patchInteractionFields; resetMode writeTime; }\n'
       '    interactions2 { type patchInteractionFields; }\n'
       '    histogram1 { type particleHistogram; patches (walls outlet); nBins 4; min 0.0004; max 0.0006; maxStoredParcels 15; }\n'
       '    zone1 { type particleZoneInfo; cellZone midZone; writer vtk; }\n') + '''    Re1 { type ReynoldsNumber; }
    We1 { type WeberNumber; sigma ''' + sigma + '''; }
}
''')
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
    # cellZone midZone (particleZoneInfo): the cells with 0.03 < x < 0.09.
    python3 - "$1" <<'PY'
import sys
cells = [i + 20 * (j + 6 * k) for k in range(3) for j in range(6) for i in range(20) if 3 <= i < 9]
open(sys.argv[1] + '/constant/polyMesh/cellZones', 'w').write(
    'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       regIOobject;\n'
    '    location    "constant/polyMesh";\n    object      cellZones;\n}\n\n1\n(\nmidZone\n{\n    type cellZone;\n'
    f'cellLabels List<label> {len(cells)}({" ".join(map(str, cells))});\n}}\n)\n')
PY
}

# makePar <dir>: the case of makeCase for a 2-processor run: the zone
# straddles the processor boundary (0.07 < x < 0.13), dataCloud and
# vtkCloud (ascii) added, split in x.
makePar() {
    python3 - "$1" <<'PY'
import re, sys
c = sys.argv[1]
cells = [i + 20 * (j + 6 * k) for k in range(3) for j in range(6) for i in range(20) if 7 <= i < 13]
open(c + '/constant/polyMesh/cellZones', 'w').write(
    'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       regIOobject;\n'
    '    location    "constant/polyMesh";\n    object      cellZones;\n}\n\n1\n(\nmidZone\n{\n    type cellZone;\n'
    f'cellLabels List<label> {len(cells)}({" ".join(map(str, cells))});\n}}\n)\n')
p = c + '/system/controlDict'
s = open(p).read()
extra = ('    dc\n    {\n        type dataCloud;\n        libs (lagrangianFunctionObjects);\n'
         '        cloud kinematicCloud;\n        field d;\n        writeControl timeStep;\n        writeInterval 50;\n'
         '        selection { all { action all; } fast { action subset; source field; field U; accept (greater 1); } }\n    }\n'
         '    vc\n    {\n        type vtkCloud;\n        libs (lagrangianFunctionObjects);\n        clouds (kinematicCloud);\n'
         '        fields (d U origId);\n        format ascii;\n        writeControl timeStep;\n        writeInterval 50;\n    }\n')
i = s.rindex('}')
open(p, 'w').write(s[:i] + extra + s[i:])
open(c + '/system/decomposeParDict', 'w').write(
    'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n'
    '    object      decomposeParDict;\n}\n\nnumberOfSubdomains 2;\nmethod simple;\n'
    'coeffs { n (2 1 1); }\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n')
PY
}

# extractPar <case> <out>: the files a decomposed run writes on the master.
extractPar() {
    local c=$1 o=$2 t f
    rm -rf "${o:?}"
    mkdir -p "$o"
    for f in ciSel ciStride; do
        cp "$c/postProcessing/$f/0/kinematicCloud.dat" "$o/cloudInfo_$f.dat"
    done
    for t in 0.1 0.2 0.3; do
        f=$c/postProcessing/lagrangian/kinematicCloud/zone1/$t
        [ -f "$f/particles.dat" ] && cp "$f/particles.dat" "$o/zone_${t}_particles.dat"
        f=$c/processor0/$t/uniform/lagrangian/kinematicCloud/kinematicCloudOutputProperties
        if [ -f "$f" ] && grep -q '^cloudFunctionObject' "$f"; then
            sed -n '/^cloudFunctionObject/,$p' "$f" | grep -A12 'zone1' > "$o/zone_${t}_properties"
        fi
    done
    for f in "$c"/postProcessing/dc/*.dat; do [ -f "$f" ] && cp "$f" "$o/dataCloud_$(basename "$f")"; done
    # vtkCloud (ascii): the points and arrays, from the piece on.
    for f in "$c"/postProcessing/vc/*.vtp; do
        [ -f "$f" ] && sed -n '/<Piece/,$p' "$f" > "$o/vtkCloud_$(basename "$f")"
    done
}

# extract <case> <out>: the compared files.
extract() {
    local c=$1 o=$2 t f
    rm -rf "${o:?}"
    mkdir -p "$o"
    for f in "$c"/postProcessing/lagrangian/kinematicCloud/particlePostProcessing1/*/*.dat; do
        [ -f "$f" ] || continue
        t=$(basename "$(dirname "$f")")
        cp "$f" "$o/post_${t}_$(basename "$f")"
    done
    cp "$c/postProcessing/avgEnds/0/surfaceFieldValue.dat" "$o/surfaceFieldValue.dat"
    for f in ciSel ciStride; do
        cp "$c/postProcessing/$f/0/kinematicCloud.dat" "$o/cloudInfo_$f.dat"
    done
    for f in "$c"/postProcessing/lagrangian/kinematicCloud/histogram1/*/*.dat; do
        [ -f "$f" ] || continue
        t=$(basename "$(dirname "$f")")
        cp "$f" "$o/histogram_${t}_$(basename "$f")"
    done
    for t in 0.1 0.2 0.3; do
        f=$c/postProcessing/lagrangian/kinematicCloud/zone1/$t
        [ -f "$f/particles.dat" ] && cp "$f/particles.dat" "$o/zone_${t}_particles.dat"
        # zoneParticles.vtp: its arrays decoded (binary base64, UInt64 header).
        [ -f "$f/zoneParticles.vtp" ] && python3 - "$f/zoneParticles.vtp" "$o/zone_${t}_vtp" <<'PY'
import base64, re, struct, sys
out = []
for m in re.finditer(r"<DataArray type='(\w+)' Name='(\w+)'[^>]*>\s*(\S*)\s*</DataArray>", open(sys.argv[1]).read()):
    raw = base64.b64decode(m.group(3))
    n = struct.unpack('<Q', raw[:8])[0]
    fmt = {'Float32': 'f', 'Int32': 'i'}[m.group(1)]
    vals = struct.unpack('<%d%s' % (n // 4, fmt), raw[8:8 + n])
    out.append(m.group(2) + ' ' + ' '.join(repr(v) for v in vals))
open(sys.argv[2], 'w').write('\n'.join(out) + '\n')
PY
        f=$c/$t/uniform/lagrangian/kinematicCloud/kinematicCloudOutputProperties
        if [ -f "$f" ] && grep -q '^cloudFunctionObject' "$f"; then
            sed -n '/^cloudFunctionObject/,$p' "$f" > "$o/zone_${t}_properties"
        fi
        for f in "$c/$t"/kinematicCloud:interactions*; do
            [ -f "$f" ] && cp "$f" "$o/$(basename "$f" | tr ':' '_')_$t"
        done
    done
    for t in 0.1 0.2; do
        for f in Re We U; do cp "$c/$t/lagrangian/kinematicCloud/$f" "$o/${f}_$t"; done
    done
}

# compare <reference dir> <dir>: the same files, words and number layout;
# numbers within TOL relative to each file's largest magnitude.
compare() {  # ref dir [tol] [floor]
    python3 - "$1" "$2" "${3:-$TOL}" "${4:-1e-14}" <<'PY'
import os, re, sys
ref, got, tol, floor = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    if not (os.path.exists(os.path.join(ref, f)) and os.path.exists(os.path.join(got, f))):
        print(f'  {f}: only in {"the reference" if os.path.exists(os.path.join(ref, f)) else "the run"}')
        ok = False
        continue
    a, b = open(os.path.join(ref, f)).read(), open(os.path.join(got, f)).read()
    if f.startswith('kinematicCloud_'):  # interaction fields: from the dimensions on
        # (v2412 ends a long list with ")" and ";" on separate lines)
        a, b = a[a.index('dimensions'):].replace(');', ') ;'), b[b.index('dimensions'):].replace(');', ') ;')
    elif f[0] in 'RWU':  # parcel fields: the list's values (headers differ)
        a, b = a.split('* //', 1)[-1], b.split('* //', 1)[-1]
        a, b = a[a.index('('):], b[b.index('('):]
    if re.sub(num, 'N', a).split() != re.sub(num, 'N', b).split():
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    # Each number relative to itself (to floor below floor).
    d = max((abs(x - y) / max(abs(x), floor) for x, y in zip(na, nb)), default=0)
    good = d <= tol
    ok &= good
    print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoUncoupledKinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for k in 0 1; do
        c="$WORK/of$k"
        rm -rf "${c:?}"
        makeCase "$c" 0.07 $k
        (cd "$c" && icoUncoupledKinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        r=$REF
        [ $k = 1 ] && r=$REFC
        extract "$c" "$r"
        echo "== reference written: $r"
    done
    c="$WORK/ofPar"
    rm -rf "${c:?}"
    makeCase "$c"
    makePar "$c"
    (cd "$c" && decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 icoUncoupledKinematicParcelFoam -parallel > log.run 2>&1) ||
        { echo "OpenFOAM failed in $c"; exit 1; }
    extractPar "$c" "$REFP"
    echo "== reference written: $REFP"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

fail=0
echo "== cloud functions"
c="$WORK/case"
rm -rf "${c:?}"
makeCase "$c"
run "$c"
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== cloud functions, pairCollision cloud (move-collide sub-cycles)"
c="$WORK/colliding"
rm -rf "${c:?}"
makeCase "$c" 0.07 1
run "$c"
extract "$c" "$c.out"
compare "$REFC" "$c.out" 1e-7 1e-3 || fail=1

MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
if command -v mpirun > /dev/null; then
    echo "== cloud functions on 2 processors (cloudInfo selection, particleZoneInfo across the processor boundary, dataCloud, vtkCloud)"
    c="$WORK/par"
    rm -rf "${c:?}"
    makeCase "$c"
    makePar "$c"
    (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; exit 1; }
    extractPar "$c" "$c.out"
    compare "$REFP" "$c.out" || fail=1
else
    echo "== cloud functions on 2 processors: skipped (no mpirun)"
fi

echo "== must-fail control: WeberNumber sigma 1% larger"
c="$WORK/control"
rm -rf "${c:?}"
makeCase "$c" 0.0707
run "$c"
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "cloud_functions_v2412_validation: PASS" || { echo "cloud_functions_v2412_validation: FAIL"; exit 1; }
