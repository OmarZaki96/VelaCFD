#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM 13/14 phaseScalarTransport function object
# and of OpenFOAM 14's phase volumeSource fvModel (incompressibleVoF) against
# stored OpenFOAM 14 results. phaseScalarTransport: a falling water
# column in a 2-D box open at the top carries a tracer in each phase,
# tracer.water with the default viscosity diffusivity and residualAlpha,
# tracer.air with a constant diffusivity and residualAlpha 1e-6 (the air
# flux is phi - alphaPhi.water). Both come from #includeFunc, so the
# built-in configuration file is used too. 10 time steps; alpha*tracer is
# written as alphaTracer.<phase>. The mesh points are OpenFOAM 14
# blockMesh's (stored). The vanLeer tracer convection amplifies round-off,
# so the linear solvers run in OpenFOAM's sequential order
# (VELA_NATURAL_DIC=1, one thread).
# volumeSource: the same box with water injected into the air above the
# column at 1e-5 m3/s with a velocity (`sources` entry of U), which makes the
# flow divergent (alpha source, p_rgh source, rho_water times the momentum
# source).
# Must-fail controls: the air tracer's D 1e-4 -> 1.01e-4; the injection rate
# 1e-5 -> 1.01e-5.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/of14_phase_scalar_transport_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_phase_scalar_transport_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_phase_scalar_transport_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14PhaseScalarTransport"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_PHASE_SCALAR_TOL:-1e-8}
END=0.01
NAMES="alpha.water tracer.water tracer.air alphaTracer.water alphaTracer.air"
INJNAMES="alpha.water U p_rgh"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Website:  https://openfoam.org                  |\n'
    printf '|   \\\\  /    A nd           | Version:  14                                    |\n'
    printf '|    \\\\/     M anipulation  |                                                 |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal wall-condition atmosphere-condition
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir D-air [injection-rate]
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.1 0 0) (0.1 0.1 0) (0 0.1 0) (0 0 0.002) (0.1 0 0.002) (0.1 0.1 0.002) (0 0.1 0.002) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; tracer.water 0; tracer.air 0; }
zones
{
    column { type box; box (-1 -1 -1) (0.042 0.062 1); values { alpha.water 1; } }
    dyeWater { type box; box (-1 0.021 -1) (0.032 0.052 1); values { tracer.water 1; } }
    dyeAir { type box; box (0.031 0.041 -1) (0.072 0.082 1); values { tracer.air 1; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      echo '#includeFunc phaseScalarTransport(field=tracer.water)'
      echo "#includeFunc phaseScalarTransport(field=tracer.air, residualAlpha=1e-6, diffusivity=constant, D=$2)"
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(alphaPhi,tracer) Gauss vanLeer;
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
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; MULES { nIter 1; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "tracer.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
        'type pressureInletOutletVelocity; value uniform (0 0 0);'
    if [ -n "${3:-}" ]; then
        { header dictionary fvModels
          printf 'injection\n{\n    type volumeSource;\n    phase water;\n'
          printf '    cellZone { type containsPoints; points ((0.075 0.085 0.001)); }\n'
          printf '    volumetricFlowRate %s;\n}\n' "$3"
        } > "$c/constant/fvModels"
        printf 'sources { injection { type uniformFixedValue; uniformValue (-0.5 -0.2 0); } }\n' >> "$c/0/U"
        rm -f "$c/system/functions"  # no tracers (they would need sources entries)
    fi
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        'type prghTotalPressure; p0 uniform 0; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
    field "$c/0/tracer.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
    field "$c/0/tracer.air" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1e-4
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    setUp "$WORK/refInjection" 1e-4 1e-5
    (cd "$WORK/refInjection" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { tail -n 20 "$WORK"/refInjection/log.*; echo "OpenFOAM failed (injection)"; exit 1; }
    mkdir -p "$REF/injection"
    for f in $INJNAMES; do gzip -9 -n -c "$WORK/refInjection/$END/$f" > "$REF/injection/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" setFields > log.setFields 2>&1 &&
        VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
r="$WORK/reference/$END"
rm -rf "${WORK:?}/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case" 1e-4
runVela "$WORK/case"
grep -q "Solving for tracer.air" "$WORK/case/log.vela" || { echo "  tracer.air was not solved"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS phaseScalarTransport tracers in both phases"
else
    echo "FAIL phaseScalarTransport tracers in both phases"; fail=1
fi

setUp "$WORK/control" 1.01e-4
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the air tracer's D"; fail=1
else
    echo "PASS must-fail control (D 1e-4 -> 1.01e-4)"
fi

ri="$WORK/reference-injection/$END"
rm -rf "${WORK:?}/reference-injection"; mkdir -p "$ri"
for f in $INJNAMES; do gunzip -c "$REF/injection/$f.gz" > "$ri/$f"; done
setUp "$WORK/injection" 1e-4 1e-5
runVela "$WORK/injection"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/injection/$END" "$ri" "$TOL" $INJNAMES; then
    echo "PASS phase volumeSource (water injected into the air)"
else
    echo "FAIL phase volumeSource (water injected into the air)"; fail=1
fi
setUp "$WORK/injectionControl" 1e-4 1.01e-5
runVela "$WORK/injectionControl"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/injectionControl/$END" "$ri" "$TOL" $INJNAMES > "$WORK/injectionControl/compare.log" 2>&1; then
    cat "$WORK/injectionControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the injection rate"; fail=1
else
    echo "PASS must-fail control (injection 1e-5 -> 1.01e-5)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 phaseScalarTransport and phase volumeSource validation: PASS" ||
    { echo "== OpenFOAM 14 phaseScalarTransport and phase volumeSource validation: FAIL"; exit 1; }
