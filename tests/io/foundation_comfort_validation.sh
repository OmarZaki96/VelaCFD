#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's steady buoyant `fluid` module (the
# hotRoomComfort tutorial's physics) with its age and comfort function
# objects, against stored OpenFOAM 13 results:
#  - steady correctBuoyantPressure: rho = thermo.rho() before the pressure
#    equation, the relaxed net pressure-buoyancy force (p_rgh itself not
#    relaxed), alphat predicted at the start of each iteration;
#  - OpenFOAM 13's alphatJayatillekeWallFunction (no heat-flux term);
#  - age: div(phi, age) == rho with laminar plus turbulent diffusion, solved
#    from zero, or from the previous age the run writes at a write time;
#    walls zeroGradient, other patches zeroInletOutlet;
#  - comfort: PMV, PPD and DR (EN ISO 7730), cloth temperature iteration,
#    mean radiation temperature from the wall temperatures;
#  - the density field the fluid module writes.
# The case: a 12 x 9 x 8 room with an inlet and an outlet wall, a cooler inflow,
# Boussinesq air, kEpsilon, 8 iterations written at 4 and 8 (the age at 8
# starts from the age of 4).
# Must-fail control: p_rgh field relaxation 1 instead of 0.7.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_comfort_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_comfort_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_comfort_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationComfort"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_COMFORT13_TOL:-1e-9}
END=8
NAMES="U p_rgh p T rho k epsilon nut alphat age PMV PPD DR"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # dir class name dimensions internal walls inlet outlet
    { header "$2" "$3"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$4" "$5"
      printf '    walls { %s }\n    inlet { %s }\n    outlet { %s }\n}\n' "$6" "$7" "$8"
    } > "$1/0/$3"
}

setUp() {  # dir pRghRelaxation
    local c=$1 relax=$2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 0 0) (4 0 0) (4 3 0) (0 3 0) (0 0 2.5) (4 0 2.5) (4 3 2.5) (0 3 2.5) );
blocks ( hex (0 1 2 3 4 5 6 7) (12 9 8) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval 4; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    age { type age; libs ("libfieldFunctionObjects.so"); diffusion on;
          writeControl writeTime; executeControl writeTime; }
    comfort { type comfort; libs ("libfieldFunctionObjects.so");
              clothing 0.1; metabolicRate 1.2; extWork 0; relHumidity 60;
              writeControl writeTime; executeControl writeTime; }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,e) bounded Gauss upwind;
    div(phi,K) bounded Gauss linear;
    div(phi,(p|rho)) bounded Gauss linear;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,age) bounded Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|e|k|epsilon|age)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors
{
    fields { p_rgh $relax; }
    equations { U 0.2; e 0.1; "(k|epsilon)" 0.7; age 1; }
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState Boussinesq; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    equationOfState { rho0 1; T0 300; beta 3e-03; }
    thermodynamics { Cv 712; hf 0; }
    transport { mu 1e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'; } \
        > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);\n'; } \
        > "$c/constant/g"
    { header uniformDimensionedScalarField pRef; printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'; } \
        > "$c/constant/pRef"
    field "$c" volVectorField U '[0 1 -1 0 0 0 0]' '(0 0 0)' 'type noSlip;' \
        'type fixedValue; value uniform (0.2 0 0);' 'type pressureInletOutletVelocity; value uniform (0 0 0);'
    field "$c" volScalarField p '[1 -1 -2 0 0 0 0]' 1e5 'type calculated; value uniform 1e5;' \
        'type calculated; value uniform 1e5;' 'type calculated; value uniform 1e5;'
    field "$c" volScalarField p_rgh '[1 -1 -2 0 0 0 0]' 0 'type fixedFluxPressure; value uniform 0;' \
        'type fixedFluxPressure; value uniform 0;' 'type prghPressure; p uniform 0; value uniform 0;'
    field "$c" volScalarField T '[0 0 0 1 0 0 0]' 297 'type fixedValue; value uniform 297;' \
        'type fixedValue; value uniform 295;' 'type inletOutlet; inletValue uniform 297; value uniform 297;'
    field "$c" volScalarField k '[0 2 -2 0 0 0 0]' 8e-2 'type kqRWallFunction; value uniform 8e-2;' \
        'type turbulentIntensityKineticEnergyInlet; intensity 0.14; value uniform 8e-2;' \
        'type inletOutlet; inletValue uniform 8e-2; value uniform 8e-2;'
    field "$c" volScalarField epsilon '[0 2 -3 0 0 0 0]' 0.23 'type epsilonWallFunction; value uniform 0.23;' \
        'type turbulentMixingLengthDissipationRateInlet; mixingLength 0.0168; value uniform 0.23;' \
        'type inletOutlet; inletValue uniform 0.23; value uniform 0.23;'
    field "$c" volScalarField nut '[0 2 -1 0 0 0 0]' 0 'type nutkWallFunction; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;'
    field "$c" volScalarField alphat '[1 -1 -1 0 0 0 0]' 0 \
        'type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF/4" "$REF/$END"
    setUp "$WORK/ref" 0.7
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for t in 4 $END; do
        for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    for f in age PMV PPD DR; do gzip -9 -n -c "$WORK/ref/0/$f" > "$REF/0-$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

rm -rf "$WORK/reference"; mkdir -p "$WORK/reference/0" "$WORK/reference/4" "$WORK/reference/$END"
for t in 4 $END; do
    for f in $NAMES; do gunzip -c "$REF/$t/$f.gz" > "$WORK/reference/$t/$f"; done
done
for f in age PMV PPD DR; do gunzip -c "$REF/0-$f.gz" > "$WORK/reference/0/$f"; done

compareAll() {  # dir
    python3 "$FIELDS" "$1/0" "$WORK/reference/0" "$TOL" age PMV PPD DR &&
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$1/4" "$WORK/reference/4" "$TOL" $NAMES &&
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$1/$END" "$WORK/reference/$END" "$TOL" $NAMES
}

fail=0
setUp "$WORK/room" 0.7
runVela "$WORK/room"
if compareAll "$WORK/room"; then
    echo "PASS comfort room"
else
    echo "FAIL comfort room"; fail=1
fi

setUp "$WORK/control" 1
runVela "$WORK/control"
if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the net-force relaxation"; fail=1
else
    echo "PASS must-fail control (p_rgh relaxation 1)"
fi

# Decomposed: 3 processors, one of them owning only inner cells (no faces on
# the Jayatilleke walls: its laminar nu exchange must still take part).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun > /dev/null; then
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    c="$WORK/parallel"
    setUp "$c" 0.7
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 3; method manual; manualCoeffs { dataFile "cellDecomposition"; }'
    } > "$c/system/decomposeParDict"
    { header labelList cellDecomposition
      echo 864; echo "("
      for ((k = 0; k < 8; ++k)); do for ((j = 0; j < 9; ++j)); do for ((i = 0; i < 12; ++i)); do
          if ((j > 0 && j < 8 && k > 0 && k < 7 && i > 0 && i < 11)); then echo 2
          elif ((i < 6)); then echo 0; else echo 1; fi
      done; done; done
      echo ")"
    } > "$c/constant/cellDecomposition"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 timeout 600 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -withZero > log.reconstructPar 2>&1) || { tail -n 20 "$c"/log.*; fail=1; }
    if [ "$fail" = 0 ] && TOL=${VELA_COMFORT13_PAR_TOL:-1e-9} compareAll "$c"; then
        echo "PASS comfort room on 3 processors (one with no wall faces)"
    else
        echo "FAIL comfort room on 3 processors"; fail=1
    fi
fi

[ "$fail" = 0 ] && echo "== foundation steady buoyant fluid, age and comfort validation: PASS" ||
    { echo "== foundation steady buoyant fluid, age and comfort validation: FAIL"; exit 1; }
