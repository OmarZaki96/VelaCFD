#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's massSource fvModel of one phase in
# compressibleVoF, against stored OpenFOAM 14 results. A 2-D box open at the
# top, liquid H2O below air (perfect gas), gravity, kEpsilon; water is
# injected in a small zone with its own temperature, velocity, k and epsilon
# (the fields' `sources` conditions; epsilon's mixingLength in the
# dimensioned form OpenFOAM 14 writes back, which a restart reads). The source enters the phase
# continuity, the alpha and p_rgh equations, the energy equation (the
# injected water's internal energy at the cell pressure) and, through the
# fvModel, the mixture momentum, k and epsilon equations. 10 time steps.
# The mesh points are OpenFOAM 14 blockMesh's (stored).
# Must-fail controls: massFlowRate 0.02 -> 0.0202, T source 330 -> 331.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/of14_compressible_vof_mass_source_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_compressible_vof_mass_source_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_compressible_vof_mass_source_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14CompressibleVoFMassSource"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_VOF_MASS_TOL:-1e-9}
END=0.001
NAMES="alpha.water U p_rgh p T k epsilon nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal walls atmosphere [sources]
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
      [ -n "${7:-}" ] && printf 'sources\n{\n    injection { %s }\n}\n' "$7"
      true
    } > "$1"
}

setUp() {  # dir massFlowRate Tsource
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.1 0 0) (0.1 0.12 0) (0 0.12 0) (0 0 0.004) (0.1 0 0.004) (0.1 0.12 0.004) (0 0.12 0.004) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 24 1) simpleGrading (1 1 1) );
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
defaultValues { alpha.water 0; }
zones
{
    pool { type box; box (-1 -1 -1) (1 0.052 1); values { alpha.water 1; } }
    step { type box; box (-1 -1 -1) (0.033 0.081 1); values { alpha.water 1; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver compressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.0001;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(alphaRhoPhi,T) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(rhoPhi,k) Gauss upwind;
    div(rhoPhi,epsilon) Gauss upwind;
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
    "alpha.water.*" { nCorrectors 2; nSubCycles 1; MULESCorr yes; solver PBiCGStab; preconditioner DILU;
                      tolerance 1e-15; relTol 0; maxIter 5000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|T|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000;
                          minIter 1; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water
      cat <<'EOF'
thermoType { type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy; }
mixture { H2O; }
EOF
    } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; }'; } \
        > "$c/constant/momentumTransport"
    { header dictionary fvModels
      cat <<EOF
injection
{
    type massSource;
    phase water;
    cellZone { type containsPoints; points ((0.0625 0.0275 0.002) (0.0675 0.0275 0.002)); }
    massFlowRate $2;
}
EOF
    } > "$c/constant/fvModels"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
        'type pressureInletOutletVelocity; value uniform (0 0 0);' \
        'type uniformFixedValue; uniformValue (0.4 0.3 0);'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' 'type fixedFluxPressure; value uniform 1e5;' \
        'type prghTotalPressure; p0 uniform 1e5; value uniform 1e5;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' 'type calculated; value uniform 1e5;' \
        'type calculated; value uniform 1e5;'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 300; value uniform 300;' \
        "type uniformFixedValue; uniformValue $3;"
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.01' 'type kqRWallFunction; value uniform 0.01;' \
        'type inletOutlet; inletValue uniform 0.01; value uniform 0.01;' \
        'type turbulentKineticEnergy; intensity 0.1;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.01' \
        'type epsilonWallFunction; value uniform 0.01;' \
        'type inletOutlet; inletValue uniform 0.01; value uniform 0.01;' \
        'type turbulentEpsilon; mixingLength mixingLength [0 1 0 0 0 0 0] 0.005;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type nutkWallFunction; value uniform 0;' \
        'type calculated; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.02 330
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; tail -n 30 "$WORK"/ref/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" setFields > log.setFields 2>&1 &&
        VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 0.02 330
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS water injected by a phase massSource (compressibleVoF, kEpsilon)"
else
    echo "FAIL water injected by a phase massSource (compressibleVoF, kEpsilon)"; fail=1
fi

control() {  # name massFlowRate Tsource
    setUp "$WORK/control-$1" "$2" "$3"
    runVela "$WORK/control-$1"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/control-$1/$END" "$r" "$TOL" $NAMES > "$WORK/control-$1/compare.log" 2>&1; then
        cat "$WORK/control-$1/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $1"; fail=1
    else
        echo "PASS must-fail control ($1)"
    fi
}
control "massFlowRate 0.02 -> 0.0202" 0.0202 330
control "T source 330 -> 331" 0.02 331

[ "$fail" = 0 ] && echo "== OpenFOAM 14 compressibleVoF phase massSource validation: PASS" ||
    { echo "== OpenFOAM 14 compressibleVoF phase massSource validation: FAIL"; exit 1; }
