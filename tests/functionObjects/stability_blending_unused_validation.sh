#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A stabilityBlendingFactor function object whose mesh-quality field is
# missing, against OpenFOAM (the v2412 pisoFoam/LES/motorBike tutorial runs
# that way: no constant/nonOrthoAngle). OpenFOAM's constructor stores the
# zero result face field, then raises a FatalError for the missing field;
# functionObjectList turns that into a warning and drops the function object,
# but the zero field stays registered. A localBlended scheme reading it then
# takes its second scheme on every face. v1912 and v2412 share this code.
#
# Case (authored for this gate): a 2-D channel, 16 x 8 cells, a sheared start,
# simpleFoam laminar, div(phi,U) Gauss localBlended linear upwind, 3 SIMPLE
# iterations with tight solvers. Fields within 1e-10 of the largest value.
# Must-fail control: VelaCFD's copy with the blended pair swapped (upwind
# linear), which a missing blending field would pick.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/stability_blending_unused_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "stability_blending_unused_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: stability_blending_unused_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam > /dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
export VELA_SOLVER_SELECTION=exact
ITERS=3

makeCase() {  # <dir> <blended pair>
    local c=$1 pair=$2
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    H='FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
    { printf "$H" dictionary blockMeshDict; cat <<'X'
scale 1;
vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 0.1) (2 0 0.1) (2 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (16 8 1) simpleGrading (1 2 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { printf "$H" dictionary controlDict; cat <<X
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $ITERS; deltaT 1;
writeControl timeStep; writeInterval $ITERS; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    blendingFactor
    {
        type stabilityBlendingFactor;
        libs (fieldFunctionObjects);
        field U;
        result UBlendingFactor;
        tolerance 0.001;
        switchNonOrtho yes;
        switchGradCc no;
        switchResiduals no;
        switchFaceWeight no;
        switchSkewness no;
        switchCo no;
        maxNonOrthogonality 20;
        minNonOrthogonality 60;
        log false;
        writeToFile false;
    }
}
X
    } > "$c/system/controlDict"
    { printf "$H" dictionary fvSchemes; cat <<X
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss localBlended $pair;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    { printf "$H" dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent no; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
X
    } > "$c/system/fvSolution"
    { printf "$H" dictionary transportProperties; printf 'transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 0.01;\n'; } > "$c/constant/transportProperties"
    { printf "$H" dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } > "$c/constant/turbulenceProperties"
    python3 - "$c" <<'PY'
import sys, math
c = sys.argv[1]
H = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
# blockMesh cell order: x fastest; y rows graded 1:2 over 8 cells.
r = 2.0 ** (1.0 / 7)
h = [r ** j for j in range(8)]
h = [x / sum(h) for x in h]
ys, y0 = [], 0.0
for x in h:
    ys.append(y0 + x / 2); y0 += x
cells = []
for y in ys:
    for i in range(16):
        xc = (i + 0.5) / 8
        cells.append("(%.17g %.17g 0)" % (4 * y * (1 - y) + 0.1 * math.sin(3 * xc), 0.05 * math.cos(5 * y + xc)))
U = H % ("volVectorField", "U") + "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d (\n%s\n);\n" % (len(cells), "\n".join(cells))
U += "boundaryField\n{\n    inlet { type fixedValue; value uniform (1 0 0); }\n    outlet { type zeroGradient; }\n    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n"
open(c + "/0/U", "w").write(U)
p = H % ("volScalarField", "p") + "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
p += "boundaryField\n{\n    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n"
open(c + "/0/p", "w").write(p)
PY
}

# Debian's v1912 fails dictionary::digest() (SHA1 stream) when it reads
# function objects: a small LD_PRELOAD library returns a fixed digest (only
# used to detect changed function-object dictionaries), as in
# tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

o="$WORK/openfoam" v="$WORK/vela"
makeCase "$o" "linear upwind"
(cd "$o" && blockMesh > log.blockMesh 2>&1 && LD_PRELOAD="$PRELOAD" simpleFoam > log.simpleFoam 2>&1) || { tail -n 20 "$o"/log.*; echo "OpenFOAM failed"; exit 1; }
grep -q "will not be used" "$o/log.simpleFoam" || { echo "OpenFOAM did not drop the function object"; exit 1; }
makeCase "$v" "linear upwind"
(cd "$v" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$v"/log.*; echo "vela failed"; exit 1; }
grep -q "the function object is not used" "$v/log.vela" || { echo "vela did not drop the function object"; exit 1; }
fail=0
echo "== localBlended with a dropped stabilityBlendingFactor: $ITERS iterations against $(command -v simpleFoam)"
python3 "$COMPARE" "$v/$ITERS" "$o/$ITERS" 1e-10 U p phi || fail=1

echo "== control: the blended pair swapped (must fail)"
c="$WORK/control"
makeCase "$c" "upwind linear"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) || { echo "vela failed: $c"; exit 1; }
if python3 "$COMPARE" "$c/$ITERS" "$o/$ITERS" 1e-10 U p phi > "$c/compare.log" 2>&1; then
    echo "control passed: the comparison cannot tell the schemes apart"
    fail=1
else
    echo "  control fails as it should"
fi
[ $fail = 0 ] && echo "stabilityBlendingFactor without its quality field: matches OpenFOAM" || {
    echo "stabilityBlendingFactor without its quality field: FAILED"
    exit 1
}
