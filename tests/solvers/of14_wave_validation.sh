#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's wave field functions and wave conditions
# against stored OpenFOAM 14 results. OpenFOAM 14 sets the initial
# alpha.water and U with the `waveAlpha` and `waveVelocity` field functions
# (internalField dictionaries; OpenFOAM 13 ran setWaves), and a waveAlpha or
# waveVelocity patch without a `value` entry starts from its cell values
# (OpenFOAM 13 needs the value). The first flux through the wave inlet is
# made from those starting values.
# The case: a 2-D wave channel, 40 x 20 cells, 400 m long, water 60 m deep
# and 40 m of air, an Airy wave entering from the left over a 1 m/s mean
# flow; incompressibleVoF, 3 steps of 0.05 s, to 1e-8.
# Must-fail control: the same run with `value uniform (0 0 0)` on the
# waveVelocity inlet, so the inlet starts at rest instead of at the cells.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of14_wave_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_wave_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_wave_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14Wave"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_OF14_WAVE_TOL:-1e-8}
END=0.15
NAMES="alpha.water U p_rgh"

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  14\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}

header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [control]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 -60 -5) (400 -60 -5) (400 40 -5) (0 40 -5) (0 -60 5) (400 -60 5) (400 40 5) (0 40 5) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 20 1) simpleGrading (1 1 1) );
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    top { type patch; faces ((3 7 6 2)); }
    bottom { type wall; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.05;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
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
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; alphaApplyPrevCorr yes;
        MULES { nIter 3; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air);'; echo 'sigma 0;'; } \
        > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant;'; echo 'nu 1e-06;'
      echo 'rho 1000;'; } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant;'; echo 'nu 1.48e-05;'
      echo 'rho 1;'; } > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [acceleration];'; echo 'value (0 -9.81 0);'
    } > "$c/constant/g"
    { header dictionary waveProperties
      cat <<'EOF'
origin (0 0 0);
direction (1 0 0);
waves ( Airy { length 100; amplitude 3; phase 0.5; angle 0; } );
UMean (1 0 0);
scale constant 1;
crossScale constant 1;
EOF
    } > "$c/constant/waveProperties"
    local inlet='type waveVelocity; libs ("libwaves.so");'
    [ "${2:-}" = control ] && inlet="$inlet value uniform (0 0 0);"
    { header volVectorField U
      cat <<EOF
dimensions [velocity];
internalField { type waveVelocity; libs ("libwaves.so"); }
boundaryField
{
    left { $inlet }
    right { type fixedValue; value uniform (1 0 0); }
    top { type pressureInletOutletVelocity; tangentialVelocity uniform (1 0 0); value uniform (1 0 0); }
    bottom { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField alpha.water
      cat <<'EOF'
dimensions [];
internalField { type waveAlpha; libs ("libwaves.so"); }
boundaryField
{
    left { type waveAlpha; libs ("libwaves.so"); }
    right { type zeroGradient; }
    top { type inletOutlet; inletValue uniform 0; value uniform 0; }
    bottom { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      cat <<'EOF'
dimensions [pressure];
internalField uniform 0;
boundaryField
{
    "(left|right|bottom)" { type fixedFluxPressure; value uniform 0; }
    top { type prghTotalPressure; p0 uniform 0; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p_rgh"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $NAMES; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/wave"
runVela "$WORK/wave"
grep -q "OpenFOAM 14 case" "$WORK/wave/log.vela" || { echo "FAIL: not read as an OpenFOAM 14 case"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/wave/$END" "$r" "$TOL" $NAMES; then echo "PASS wave"; else echo "FAIL wave"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the inlet's starting values"; fail=1
else
    echo "PASS must-fail control (inlet starts at rest)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 wave field functions validation: PASS" ||
    { echo "== OpenFOAM 14 wave field functions validation: FAIL"; exit 1; }
