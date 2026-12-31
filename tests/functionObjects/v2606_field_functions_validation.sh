#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the field function objects that OpenFOAM v2412/v2606
# added and that the v2606 tutorials use:
#   log               scale*log(max(k, clip)) + offset (clip below some cells)
#   pow               scale*pow(k, n) + offset
#   relativeVelocity  U - Omega x (C - origin) in rotating cells: a single
#                     whole-mesh specification with a copied background, and
#                     a multi-zone one (zone named by key, zone by regular
#                     expression through `zone`, rpm and n speeds) on a
#                     specified background; zeroGradient boundaries
# on a two-block 8x6 mesh with analytic U and k, run by `postProcess -time 0`.
# Checked against stored OpenFOAM v2606 (2606.0~rc2) results, relative 1e-12.
# relativeVelocity rotationMode solidBodyRotation: a pimpleFoam run turning
# a cellZone with dynamicMeshDict's solidBody rotatingMotion (axis not of
# unit length, omega a table), U_relative of the last time.
# Must-fail controls: a wrong clip, relativeVelocity with the axis reversed,
# and the solid-body rotation with its axis normalised, all differ from the
# reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/v2606_field_functions_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2606_field_functions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_field_functions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2606FieldFunctions"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="logk powk Urel Uzones"

header() {  # <class> <object>
    printf '/*  | \\\\    /   O peration     | Version:  v2606                                 |  */\n'
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

setup() {  # <dir> <clip> <axis of the whole-mesh rotation>
    local d=$1 clip=$2 axis=$3
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<X
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  15;
timePrecision   6;
runTimeModifiable false;
functions
{
    read { type readFields; libs (fieldFunctionObjects); fields (U k); }
    log1
    {
        type            log;
        libs            (fieldFunctionObjects);
        field           k;
        clip            $clip;
        checkDimensions false;
        scale           1.5;
        offset          0.25;
        result          logk;
    }
    pow1
    {
        type            pow;
        libs            (fieldFunctionObjects);
        field           k;
        n               0.25;
        checkDimensions false;
        scale           0.5;
        offset          2.5;
        result          powk;
    }
    rel1
    {
        type            relativeVelocity;
        libs            (fieldFunctionObjects);
        result          Urel;
        rotationMode    specified;
        backgroundMode  copy;
        specified
        {
            origin  (0.3 0.2 0);
            axis    $axis;
            omega   2.5;
        }
    }
    rel2
    {
        type            relativeVelocity;
        libs            (fieldFunctionObjects);
        result          Uzones;
        rotationMode    specified;
        backgroundMode  specified;
        refVelocity     (0.1 -0.2 0.05);
        specified
        {
            inner
            {
                origin  (0.5 0.5 0);
                axis    (0 0 2);
                rpm     30;
            }
            second
            {
                origin  (1 0 0);
                axis    (1 1 1);
                n       0.5;
                zone    "out.*";
            }
        }
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (0.5 0 0) (0.5 1 0) (0 1 0) (0 0 0.1) (0.5 0 0.1) (0.5 1 0.1) (0 1 0.1)
          (1.1 0.1 0) (1.2 0.9 0) (1.1 0.1 0.1) (1.2 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) inner (4 6 1) simpleGrading (1 2 1)
        hex (1 8 9 2 5 10 11 6) outerA (4 6 1) simpleGrading (0.5 2 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (8 9 11 10) (0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9)); }
    frontAndBack { type empty; faces ((0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; printf 'SIMPLE {}\n'; } > "$d/system/fvSolution"
}

# Analytic U and k at the cell centres (from the mesh points: the cells are
# hexahedra, so the point average is close enough to place the values; they
# only have to be the same file for both codes).
fields() {  # <dir>
    python3 - "$1" <<'PY'
import math, os, re, sys
d = sys.argv[1]
def body(f):
    t = open(f).read()
    t = re.sub(r'/\*.*?\*/', '', t, flags=re.S)
    t = t[t.index('}', t.index('FoamFile')) + 1:]
    return t
def lst(f):
    t = body(f)
    m = re.search(r'(\d+)\s*\(', t)
    return t[m.end():], int(m.group(1))
pts_t, n = lst(os.path.join(d, 'constant/polyMesh/points'))
pts = [tuple(map(float, p.split())) for p in re.findall(r'\(([^()]+?)\)', pts_t)[:n]]
faces_t, nf = lst(os.path.join(d, 'constant/polyMesh/faces'))
faces = [list(map(int, f.split())) for f in re.findall(r'\d+\(([^()]*)\)', faces_t)[:nf]]
own_t, _ = lst(os.path.join(d, 'constant/polyMesh/owner'))
own = list(map(int, own_t.split(')')[0].split()))
nei_t, _ = lst(os.path.join(d, 'constant/polyMesh/neighbour'))
nei = list(map(int, nei_t.split(')')[0].split()))
nc = max(own) + 1
cp = [set() for _ in range(nc)]
for i, f in enumerate(faces):
    cp[own[i]].update(f)
    if i < len(nei): cp[nei[i]].update(f)
cc = [tuple(sum(pts[p][k] for p in s) / len(s) for k in range(3)) for s in cp]
def hdr(cls, obj):
    return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n'
            '    object      %s;\n}\n' % (cls, obj))
k = ['%.15g' % (1e-4 + 0.02 * (x * x + 0.5 * y) * (1 + math.sin(7 * x))) for x, y, z in cc]
U = ['(%.15g %.15g %.15g)' % (math.cos(3 * y) + x, 0.5 * math.sin(2 * x) - y, 0.1 * x * y) for x, y, z in cc]
with open(os.path.join(d, '0/k'), 'w') as o:
    o.write(hdr('volScalarField', 'k') + 'dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n%s\n)\n;\n' % (nc, '\n'.join(k)))
    o.write('boundaryField\n{\n    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n')
with open(os.path.join(d, '0/U'), 'w') as o:
    o.write(hdr('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d\n(\n%s\n)\n;\n' % (nc, '\n'.join(U)))
    o.write('boundaryField\n{\n    walls { type fixedValue; value uniform (0.2 0.1 0); }\n    frontAndBack { type empty; }\n}\n')
PY
}

compare() {  # <dir> [<time> <reference dir> <fields>] -> 0 when every field matches
    python3 - "$1/${2:-0}" "${3:-$REF}" ${4:-$FIELDS} <<'PY'
import re, sys
out, ref, names = sys.argv[1], sys.argv[2], sys.argv[3:]
def nums(f):
    t = open(f).read()
    t = t[t.index('dimensions'):]
    return [float(x) for x in re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', t)]
def kinds(f):
    t = open(f).read()
    return re.findall(r'type\s+(\w+);', t)
ok = True
for n in names:
    a, b = nums('%s/%s' % (out, n)), nums('%s/%s' % (ref, n))
    if len(a) != len(b) or kinds('%s/%s' % (out, n)) != kinds('%s/%s' % (ref, n)):
        print('%-8s layout differs (%d vs %d numbers)' % (n, len(a), len(b))); ok = False; continue
    worst = max((abs(x - y) / max(abs(y), 1e-30) if abs(x - y) > 1e-14 else 0.0) for x, y in zip(a, b))
    print('%-8s max relative difference %.3g' % (n, worst))
    if worst > 1e-12: ok = False
sys.exit(0 if ok else 1)
PY
}

run() {  # <dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    fields "$1"
    (cd "$1" && "$BUILD/vela" postProcess -time 0 > log.postProcess 2>&1)
}

# rotationMode solidBodyRotation: a pimpleFoam run whose dynamicMeshDict
# turns the cellZone rotor (solidBody rotatingMotion, axis (0 0 2) as
# written, omega a table of time); relativeVelocity at every step, U_relative
# written at 0.03. <mode> solidBody, or specified (the control: the same
# rotation with the axis normalised, as the specified mode does).
solidCase() {  # <dir> <mode>
    local d=$1
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    local rel="rotationMode solidBodyRotation;"
    [ "$2" = specified ] &&
        rel="rotationMode specified; specified { origin (0.5 0.5 0); axis (0 0 2); omega 1.6; zone rotor; }"
    { header dictionary controlDict; cat <<X
application     pimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.03;
deltaT          0.01;
writeControl    timeStep;
writeInterval   3;
writeFormat     ascii;
writePrecision  17;
timePrecision   6;
runTimeModifiable false;
functions
{
    relVel
    {
        type relativeVelocity; libs (fieldFunctionObjects);
        executeControl timeStep; writeControl writeTime;
        backgroundMode copy;
        $rel
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0 0) (2 0 0) (0 1 0) (1 1 0) (2 1 0)
          (0 0 0.1) (1 0 0.1) (2 0 0.1) (0 1 0.1) (1 1 0.1) (2 1 0.1));
blocks (hex (0 1 4 3 6 7 10 9) rotor (6 6 1) simpleGrading (1 1 1)
        hex (1 2 5 4 7 8 11 10) (6 6 1) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 6 9 3) (2 5 11 8) (0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)); }
    frontAndBack { type empty; faces ((0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
    pFinal { $p; }
    "pcorr.*" { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; correctPhi no; }
X
    } > "$d/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 0.01;"; } > "$d/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$d/constant/turbulenceProperties"
    { header dictionary dynamicMeshDict; cat <<'X'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
cellZone rotor;
solidBodyMotionFunction rotatingMotion;
origin (0.5 0.5 0);
axis (0 0 2);
omega table ((0 1) (0.1 3));
X
    } > "$d/constant/dynamicMeshDict"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { walls { type movingWallVelocity; value uniform (0 0 0); } frontAndBack { type empty; } }
X
    } > "$d/0/U"
    { header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }
X
    } > "$d/0/p"
}

if [ -n "$MAKE_REFERENCE" ]; then
    setup "$WORK/ref" 1e-3 "(0 0 1)"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1)
    fields "$WORK/ref"
    (cd "$WORK/ref" && postProcess -time 0 > log.postProcess 2>&1)
    mkdir -p "$REF/solidBody"
    for f in $FIELDS; do cp "$WORK/ref/0/$f" "$REF/$f"; done
    solidCase "$WORK/refSolid" solidBody
    (cd "$WORK/refSolid" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1)
    cp "$WORK/refSolid/0.03/U_relative" "$REF/solidBody/U_relative"
    echo "reference written to $REF"
    exit 0
fi

setup "$WORK/case" 1e-3 "(0 0 1)"
run "$WORK/case"
compare "$WORK/case"
echo "PASS log, pow, relativeVelocity (whole mesh, copied background; zones by key and by regex, rpm and n)"

setup "$WORK/clip" 1e-2 "(0 0 1)"
run "$WORK/clip"
if compare "$WORK/clip" > "$WORK/clip/compare.log"; then
    echo "FAIL must-fail control: a wrong clip matched"; exit 1
fi
setup "$WORK/axis" 1e-3 "(0 0 -1)"
run "$WORK/axis"
if compare "$WORK/axis" > "$WORK/axis/compare.log"; then
    echo "FAIL must-fail control: the reversed axis matched"; exit 1
fi

runSolid() {  # <dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.pimpleFoam 2>&1) ||
        { tail -20 "$1/log.pimpleFoam"; exit 1; }
}
solidCase "$WORK/solid" solidBody
runSolid "$WORK/solid"
compare "$WORK/solid" 0.03 "$REF/solidBody" U_relative
echo "PASS relativeVelocity rotationMode solidBodyRotation (moving cellZone, axis as written, omega(t))"
solidCase "$WORK/solidNorm" specified
runSolid "$WORK/solidNorm"
if compare "$WORK/solidNorm" 0.03 "$REF/solidBody" U_relative > "$WORK/solidNorm/compare.log"; then
    echo "FAIL must-fail control: the normalised axis matched"; exit 1
fi
echo "PASS must-fail controls (wrong clip, reversed axis, normalised solid-body axis)"
