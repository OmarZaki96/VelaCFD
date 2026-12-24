#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the advective outlet in the momentum equation, against
# OpenFOAM v1912. The explicit part of the viscous stress takes grad(U),
# whose boundary value on a mixed patch comes from the patch snGrad: on an
# advective outlet that snGrad uses the refValue and valueFraction the
# equation's construction has just updated, before the face values are
# evaluated again. Taking it from the (older) face values put pisoFoam
# runs off by up to 1e-5 from the first step.
#
# Case: a channel 4 x 2 x 2 (24 x 12 x 12 cells, graded towards both
# walls, cyclic sides), a non-uniform start field, pisoFoam laminar and
# with Smagorinsky LES, backward ddt, 3 steps, every linear solver
# converged to 1e-15. U and p must agree within 1e-10 of their largest
# value at every step. Must-fail control: nu x 1.0001.
#
# Usage: tests/solvers/advective_outlet_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "advective_outlet_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: advective_outlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
FIELDS="$HERE/compare_fields.py"
TOL=1e-10
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v pisoFoam >/dev/null || { echo "OpenFOAM is not sourced (pisoFoam not found)"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

H='FoamFile { version 2.0; format ascii; class dictionary; object x; }'
# makeCase dir laminar|LES nu
makeCase() {
    local c=$1 sim=$2 nu=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    cat > "$c/system/controlDict" <<EOD
$H
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.015; deltaT 0.005;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    cat > "$c/system/blockMeshDict" <<EOD
$H
vertices ((0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 2) (4 0 2) (4 1 2) (0 1 2)
          (4 2 0) (0 2 0) (4 2 2) (0 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (24 6 12) simpleGrading (1 4 1)
        hex (3 2 8 9 7 6 10 11) (24 6 12) simpleGrading (1 0.25 1));
boundary (
 inlet { type patch; faces ((0 4 7 3) (3 7 11 9)); }
 outlet { type patch; faces ((1 2 6 5) (2 8 10 6)); }
 walls { type wall; faces ((0 1 5 4) (9 11 10 8)); }
 front { type cyclic; neighbourPatch back; faces ((0 3 2 1) (3 9 8 2)); }
 back { type cyclic; neighbourPatch front; faces ((4 5 6 7) (7 6 10 11)); }
);
EOD
    cat > "$c/system/fvSchemes" <<EOD
$H
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    cat > "$c/system/fvSolution" <<EOD
$H
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    pFinal { \$p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    UFinal { \$U; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    printf '%s\ntransportModel Newtonian; nu %s;\n' "$H" "$nu" > "$c/constant/transportProperties"
    if [ "$sim" = LES ]; then
        printf '%s\nsimulationType LES; LES { LESModel Smagorinsky; turbulence on; printCoeffs off; SmagorinskyCoeffs { Ce 1.048; Ck 0.0265; } delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }\n' "$H" > "$c/constant/turbulenceProperties"
    else
        printf '%s\nsimulationType laminar;\n' "$H" > "$c/constant/turbulenceProperties"
    fi
    python3 - "$c" <<'PY'
import math, sys
c = sys.argv[1]
n = 24 * 12 * 12
vals = ["(%r %r %r)" % (5 + 0.5 * math.sin(0.37 * i), 0.3 * math.cos(0.11 * i), 0.2 * math.sin(0.07 * i)) for i in range(n)]
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
with open(c + "/0/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") +
            "internalField nonuniform List<vector> %d\n(\n%s\n);\n" % (n, "\n".join(vals)) +
            "boundaryField\n{\n inlet { type fixedValue; value uniform (5 0.2 0.1); }\n"
            " outlet { type advective; value uniform (5 0 0); }\n walls { type noSlip; }\n"
            " front { type cyclic; }\n back { type cyclic; }\n}\n")
with open(c + "/0/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }"
            " walls { type zeroGradient; } front { type cyclic; } back { type cyclic; } }\n")
with open(c + "/0/nut", "w") as f:
    f.write(head("volScalarField", "nut", "[0 2 -1 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }"
            " walls { type zeroGradient; } front { type cyclic; } back { type cyclic; } }\n")
PY
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

# compare vela-dir of-dir: every step within TOL.
compare() {
    local ok=0 t
    for t in 0.005 0.01 0.015; do
        python3 "$FIELDS" "$1/$t" "$2/$t" "$TOL" U p || ok=1
    done
    return $ok
}

for sim in laminar LES; do
    makeCase "$WORK/of_$sim" "$sim" 2e-3
    (cd "$WORK/of_$sim" && pisoFoam > log.pisoFoam 2>&1) || { tail -20 "$WORK/of_$sim/log.pisoFoam"; exit 1; }
    makeCase "$WORK/vela_$sim" "$sim" 2e-3
    (cd "$WORK/vela_$sim" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -20 "$WORK/vela_$sim/log.vela"; exit 1; }
    echo "== advective outlet, pisoFoam $sim (must PASS)"
    compare "$WORK/vela_$sim" "$WORK/of_$sim" || { echo "FAIL: advective outlet $sim"; exit 1; }
done
makeCase "$WORK/control" laminar 2.0002e-3
(cd "$WORK/control" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -20 "$WORK/control/log.vela"; exit 1; }
echo "== nu x 1.0001 (must FAIL)"
if compare "$WORK/control" "$WORK/of_laminar"; then
    echo "FAIL: the must-fail control passed"
    exit 1
fi
echo "advective outlet validation passed"
