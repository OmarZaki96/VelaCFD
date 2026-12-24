#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the cellCoBlended interpolation scheme (OpenFOAM 13
# incompressibleVoF, the planingHullW3 tutorial's div(rhoPhi,U)) against
# stored OpenFOAM 13 results: a 2-D dam break (1 m box, 24 x 24 cells, a
# water column of 0.4 x 0.5 m), laminar, 40 steps of 2 ms with
#   div(rhoPhi,U) Gauss cellCoBlended 0.02 linearUpwind grad(U) 0.08 upwind;
# so the cell Courant numbers (0.5 dt sum|phi|/V, here of the mass flux
# rhoPhi divided by interpolate(rho)) span both blending bounds. The blend
# moves U by about 0.3 against plain linearUpwind.
# Must-fail control: Co2 0.08 -> 0.09.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_cell_co_blended_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_cell_co_blended_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_cell_co_blended_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationCellCoBlended"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CELL_CO_BLENDED_TOL:-1e-8}
END=0.08
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir Co2
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.05) (1 0 0.05) (1 1 0.05) (0 1 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (24 24 1) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.002;
writeControl timeStep; writeInterval 40; writeFormat ascii; writePrecision 15;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss cellCoBlended 0.02 linearUpwind grad(U) $2 upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes;
        MULES { nIter 10; tolerance 1e-15; }
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; minIter 1;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; minIter 1; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions (boxToCell { box (0 0 -1) (0.4 0.5 1); fieldValues (volScalarFieldValue alpha.water 1); });
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
        'type pressureInletOutletVelocity; value uniform (0 0 0);'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        'type prghTotalPressure; p0 uniform 0; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
}

NAMES="U p_rgh p alpha.water"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref" 0.08
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

ref=$WORK/reference/$END
rm -rf "${WORK:?}/reference"; mkdir -p "$ref"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

fail=0
setUp "$WORK/case" 0.08
runVela "$WORK/case"
if python3 "$FIELDS" "$WORK/case/$END" "$ref" "$TOL" $NAMES; then
    echo "PASS cellCoBlended"
else
    echo "FAIL cellCoBlended"; fail=1
fi

setUp "$WORK/control" 0.09
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$END" "$ref" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the blending bound Co2"; fail=1
else
    echo "PASS must-fail control (Co2 0.08 -> 0.09)"
fi

[ "$fail" = 0 ] && echo "== foundation cellCoBlended validation: PASS" || {
    echo "== foundation cellCoBlended validation: FAIL"
    exit 1
}
