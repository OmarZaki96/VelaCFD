#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's field-relaxation "Final" rule against
# stored OpenFOAM 13 results. OpenFOAM 13/14's pisoControl marks the last
# PISO corrector of EVERY outer iteration final (pisoControl::isFinal), so
# p.relax() uses "<p>Final" there (when given) and "<p>" on the other
# correctors; v1912/v2412 use "<p>Final" on the last outer iteration only.
# Two cases, each with nOuterCorrectors 2 and p (p_rgh) 0.7, pFinal
# (p_rghFinal) 1:
# - incompressibleVoF: a 2-D tank, 40 x 20 cells, water under air, half the
#   water starting at 1 m/s, nCorrectors 3, 3 steps of 0.05 s;
# - incompressibleFluid: the lid-driven cavity, 20 x 20, nu 0.01,
#   nCorrectors 2, 3 steps of 0.005 s.
# Fields to 1e-8 (before the fix: tank U 6e-3, cavity U 0.55 off).
# The fix itself comes with the foundationRelaxation work (relaxFinal in
# incompressible.hpp); this gate adds the VoF tank and the bare-cavity case.
# Must-fail controls: the same runs without the Final entry, so the 0.7
# factor applies on every corrector.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of13_pressure_relax_final_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_pressure_relax_final_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_pressure_relax_final_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13PressureRelaxFinal"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_OF13_RELAX_FINAL_TOL:-1e-8}
END=0.15
CEND=0.015
TNAMES="alpha.water U p_rgh p phi"
CNAMES="U p phi"

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  13\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}

header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUpTank() {  # dir [control]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 -60 -5) (400 -60 -5) (400 40 -5) (0 40 -5) (0 -60 5) (400 -60 5) (400 40 5) (0 40 5) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 20 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4)); }
    top { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom latestTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.05;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha.water 0 volVectorFieldValue U (0 0 0) );
regions
(
    boxToCell { box (-1 -61 -10) (401 0 10); fieldValues ( volScalarFieldValue alpha.water 1 ); }
    boxToCell { box (-1 -61 -10) (200 0 10); fieldValues ( volVectorFieldValue U (1 0 0) ); }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    local pcorr='pcorr { solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0.05; maxIter 5000; }'
    local final='p_rghFinal 1;'
    [ "${2:-}" = control ] && final=''
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.water.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; alphaApplyPrevCorr yes;
        MULES { nIter 3; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000;
    }
    $pcorr
    pcorrFinal { solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { fields { p_rgh 0.7; $final } equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air);'; echo 'sigma 0;'; } \
        > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant;'; echo 'nu 1e-06;'
      echo 'rho 1000;'; } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant;'; echo 'nu 1.48e-05;'
      echo 'rho 1;'; } > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0];'; echo 'value (0 -9.81 0);'
    } > "$c/constant/g"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    walls { type noSlip; }
    top { type pressureInletOutletVelocity; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField alpha.water
      cat <<'EOF'
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    walls { type zeroGradient; }
    top { type inletOutlet; inletValue uniform 0; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    walls { type fixedFluxPressure; value uniform 0; }
    top { type prghTotalPressure; p0 uniform 0; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p_rgh"
}


setUpCavity() {  # dir [control]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $CEND; deltaT 0.005;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    local final='pFinal 1;'
    [ "${2:-}" = control ] && final=''
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { fields { p 0.7; $final } equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant;'; echo 'nu 0.01;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall { type zeroGradient; }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA/tank" "$DATA/cavity"
    setUpTank "$WORK/refTank"
    (cd "$WORK/refTank" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { tail -n 20 "$WORK"/refTank/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $TNAMES; do gzip -9 -n -c "$WORK/refTank/$END/$f" > "$DATA/tank/$f.gz"; done
    setUpCavity "$WORK/refCavity"
    (cd "$WORK/refCavity" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refCavity/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $CNAMES; do gzip -9 -n -c "$WORK/refCavity/$CEND/$f" > "$DATA/cavity/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $TNAMES; do [ -s "$DATA/tank/$f.gz" ] || { echo "missing reference $DATA/tank/$f.gz"; exit 1; }; done
for f in $CNAMES; do [ -s "$DATA/cavity/$f.gz" ] || { echo "missing reference $DATA/cavity/$f.gz"; exit 1; }; done

runVela() {  # dir [setFields]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        if [ "${2:-}" = setFields ]; then "$BUILD/vela" setFields > log.setFields 2>&1; fi &&
        OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

rm -rf "$WORK/reference"; mkdir -p "$WORK/reference/tank/$END" "$WORK/reference/cavity/$CEND"
for f in $TNAMES; do gunzip -c "$DATA/tank/$f.gz" > "$WORK/reference/tank/$END/$f"; done
for f in $CNAMES; do gunzip -c "$DATA/cavity/$f.gz" > "$WORK/reference/cavity/$CEND/$f"; done

fail=0
check() {  # label dir time refdir names...
    local label=$1 dir=$2 t=$3 ref=$4; shift 4
    if python3 "$FIELDS" "$dir/$t" "$ref/$t" "$TOL" "$@"; then echo "PASS $label"; else echo "FAIL $label"; fail=1; fi
}
mustFail() {  # label dir time refdir names...
    local label=$1 dir=$2 t=$3 ref=$4; shift 4
    if python3 "$FIELDS" "$dir/$t" "$ref/$t" "$TOL" "$@" > "$dir/compare.log" 2>&1; then
        cat "$dir/compare.log"; echo "must-fail control PASSED: $label"; fail=1
    else echo "PASS must-fail control ($label)"; fi
}

setUpTank "$WORK/tank"; runVela "$WORK/tank" setFields
# shellcheck disable=SC2086
check "incompressibleVoF tank" "$WORK/tank" "$END" "$WORK/reference/tank" $TNAMES
setUpTank "$WORK/tankControl" control; runVela "$WORK/tankControl" setFields
# shellcheck disable=SC2086
mustFail "tank without p_rghFinal" "$WORK/tankControl" "$END" "$WORK/reference/tank" $TNAMES

setUpCavity "$WORK/cavity"; runVela "$WORK/cavity"
# shellcheck disable=SC2086
check "incompressibleFluid cavity" "$WORK/cavity" "$CEND" "$WORK/reference/cavity" $CNAMES
setUpCavity "$WORK/cavityControl" control; runVela "$WORK/cavityControl"
# shellcheck disable=SC2086
mustFail "cavity without pFinal" "$WORK/cavityControl" "$CEND" "$WORK/reference/cavity" $CNAMES

[ "$fail" = 0 ] && echo "== OpenFOAM 13 pressure relaxation Final rule validation: PASS" ||
    { echo "== OpenFOAM 13 pressure relaxation Final rule validation: FAIL"; exit 1; }
