#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of three OpenFOAM 13 incompressibleVoF rules against stored
# OpenFOAM 13 results:
# - the initial flux correction (CorrectPhi before the time loop) solves
#   pcorr with the `pcorr` settings even when `pcorrFinal` exists (OpenFOAM's
#   solution control never marks that solve final);
# - the alpha flux is written and read back as alphaPhi.<phase>, not v1912's
#   alphaPhi0.<phase>, so a run restarts from OpenFOAM's own output;
# - the mixture density rho is written.
# The case: a 2-D tank, 40 x 20 cells, 400 m long, water 60 m deep under 40 m
# of air, the left half of the water starting at 1 m/s (a divergent start, so
# the first correction is not trivial); pcorr is a diagonal PCG to relTol
# 0.05, pcorrFinal to relTol 0. 3 steps of 0.05 s from 0, and 1 step
# restarted from OpenFOAM 13's own 0.1 fields, both to 1e-8.
# Must-fail control: the same run without the `pcorr` entry, so the first
# correction is solved with the pcorrFinal settings.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of13_vof_pcorr_names_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_vof_pcorr_names_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_vof_pcorr_names_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13VoFPcorrNames"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_OF13_VOF_PCORR_TOL:-1e-8}
END=0.15
MID=0.1
NAMES="alpha.water U p_rgh p phi rho alphaPhi.water"
# The fields a restart reads from the start time.
INPUTS="alpha.water U p_rgh alphaPhi.water"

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

setUp() {  # dir [control]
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
    [ "${2:-}" = control ] && pcorr=''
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

# restartFrom src dst: a case that starts at $MID from src's $MID fields.
restartFrom() {
    rm -rf "$2"; mkdir -p "$2"
    cp -r "$1/constant" "$1/system" "$2/"
    mkdir -p "$2/$MID"
    for f in $INPUTS; do cp "$1/$MID/$f" "$2/$MID/"; done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA/run" "$DATA/start" "$DATA/restart"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/run/$f.gz"; done
    for f in $INPUTS; do gzip -9 -n -c "$WORK/ref/$MID/$f" > "$DATA/start/$f.gz"; done
    restartFrom "$WORK/ref" "$WORK/refRestart"
    (cd "$WORK/refRestart" && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refRestart/log.*; echo "OpenFOAM restart failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/refRestart/$END/$f" > "$DATA/restart/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for d in run restart; do
    for f in $NAMES; do [ -s "$DATA/$d/$f.gz" ] || { echo "missing reference $DATA/$d/$f.gz"; exit 1; }; done
done
for f in $INPUTS; do [ -s "$DATA/start/$f.gz" ] || { echo "missing reference $DATA/start/$f.gz"; exit 1; }; done

runVela() {  # dir [mesh]
    (cd "$1" && if [ "${2:-}" = mesh ]; then
        "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1
    fi && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

for d in run restart; do
    r="$WORK/reference/$d/$END"
    rm -rf "$WORK/reference/$d"; mkdir -p "$r"
    for f in $NAMES; do gunzip -c "$DATA/$d/$f.gz" > "$r/$f"; done
done

fail=0
setUp "$WORK/tank"
runVela "$WORK/tank" mesh
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/tank/$END" "$WORK/reference/run/$END" "$TOL" $NAMES; then echo "PASS run from 0"
else echo "FAIL run from 0"; fail=1; fi
[ ! -e "$WORK/tank/$END/alphaPhi0.water" ] || { echo "FAIL: v1912's alphaPhi0.water written"; fail=1; }

# Restart from OpenFOAM 13's own 0.1 fields (the mesh from Vela's run).
rm -rf "$WORK/restart"; mkdir -p "$WORK/restart/$MID"
cp -r "$WORK/tank/constant" "$WORK/tank/system" "$WORK/restart/"
for f in $INPUTS; do gunzip -c "$DATA/start/$f.gz" > "$WORK/restart/$MID/$f"; done
runVela "$WORK/restart"
grep -q "Restarting alpha" "$WORK/restart/log.vela" || { echo "FAIL: restart did not read alphaPhi.water"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/restart/$END" "$WORK/reference/restart/$END" "$TOL" $NAMES; then
    echo "PASS restart from OpenFOAM 13's output"
else echo "FAIL restart from OpenFOAM 13's output"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control" mesh
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference/run/$END" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1
then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see which settings solved the first correction"; fail=1
else
    echo "PASS must-fail control (first correction with the pcorrFinal settings)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 incompressibleVoF pcorr and field names validation: PASS" ||
    { echo "== OpenFOAM 13 incompressibleVoF pcorr and field names validation: FAIL"; exit 1; }
