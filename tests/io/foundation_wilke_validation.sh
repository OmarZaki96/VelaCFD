#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's multicomponentFluid module with
# hePsiThermo against stored OpenFOAM 13 results. It checks the module's
# pressure corrector for a psi thermo (the fluid module's, not v1912
# reactingFoam's) and coefficientWilkeMulticomponentMixture, which mixes the
# species' viscosities and conductivities by Wilke's equation.
# The case: a 2-D counterflow box, 50 x 20 cells, methane entering from the
# left and air from the right into hot nitrogen, chemistry off, 20 steps.
# The species are convected with upwind: limited multivariate schemes react
# to round-off-sized mass fractions (1e-190) that the linear solvers leave
# differently.
# Must-fail control: the same case with multicomponentMixture (mass-fraction
# mixed transport coefficients).
# Relaxation case: 5 steps with nOuterCorrectors 3 and fields { rho 0.7; },
# equations 0.7. OpenFOAM 13 stores rho's previous iterate at the top of the
# PIMPLE loop, before the first iteration's rhoEqn, and relaxes
# rho = thermo.rho() towards it at the start of every corrector. Its control
# drops the rho factor.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_wilke_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_wilke_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_wilke_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationWilke"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_WILKE13_TOL:-1e-10}
END=0.0002
RELAX_END=5e-05
RELAX_PIMPLE='nOuterCorrectors 3; nCorrectors 2;'
RELAX='fields { rho 0.7; } equations { ".*" 0.7; }'
NAMES="U p T CH4 O2 N2"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

scalarField() {  # dir name internal fuel air outlet dimensions
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$7" "$3"
      printf '    fuel { %s }\n    air { %s }\n    outlet { %s }\n    frontAndBack { type empty; }\n}\n' "$4" "$5" "$6"
    } > "$1/0/$2"
}

species() {  # name W As Ts Tcommon high low
    printf '%s\n{\n    specie { molWeight %s; }\n' "$1" "$2"
    printf '    thermodynamics { Tlow 200; Thigh 5000; Tcommon 1000;\n        highCpCoeffs (%s);\n        lowCpCoeffs (%s); }\n' "$5" "$6"
    printf '    transport { As %s; Ts %s; }\n}\n' "$3" "$4"
}

setUp() {  # dir mixture [end PIMPLE-correctors relaxation-body]
    local c=$1 mixture=$2 end=${3:-$END} corr=${4:-'nOuterCorrectors 1; nCorrectors 2;'} relax=${5:-}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ( (0 -10 -1) (20 -10 -1) (20 10 -1) (0 10 -1) (0 -10 1) (20 -10 1) (20 10 1) (0 10 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (50 20 1) simpleGrading (1 1 1) );
boundary
(
    fuel { type patch; faces ((0 4 7 3)); }
    air { type patch; faces ((1 2 6 5)); }
    outlet { type patch; faces ((0 1 5 4) (7 6 2 3)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT 1e-05;
writeControl runTime; writeInterval $end; purgeWrite 0;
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
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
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
    "rho.*" { solver diagonal; }
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|h|Yi)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; $corr nNonOrthogonalCorrectors 0; }
EOF
      if [ -n "$relax" ]; then printf 'relaxationFactors { %s }\n' "$relax"; fi
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<EOF
thermoType
{
    type hePsiThermo; mixture $mixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (CH4 O2 N2);
defaultSpecie N2;
EOF
      species CH4 16.0428 1.0194e-06 171.06 \
          "1.63543 0.0100844 -3.36924e-06 5.34973e-10 -3.15528e-14 -10005.6 9.9937" \
          "5.14988 -0.013671 4.91801e-05 -4.84744e-08 1.66694e-11 -10246.6 -4.64132"
      species O2 31.9988 1.753e-06 139 \
          "3.69758 0.00061352 -1.25884e-07 1.77528e-11 -1.13644e-15 -1233.93 3.18917" \
          "3.21294 0.00112749 -5.75615e-07 1.31388e-09 -8.76855e-13 -1005.25 6.03474"
      species N2 28.0134 1.401e-06 107 \
          "2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053" \
          "3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44486e-12 -1020.9 3.95037"
    } > "$c/constant/physicalProperties"
    { header dictionary chemistryProperties; echo 'chemistry off;'; } > "$c/constant/chemistryProperties"
    { header dictionary combustionProperties; echo 'combustionModel none;'; } > "$c/constant/combustionProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    local io='type inletOutlet; inletValue uniform'
    scalarField "$c" CH4 0 'type fixedValue; value uniform 1;' 'type fixedValue; value uniform 0;' \
        "$io 0; value uniform 0;" '[0 0 0 0 0 0 0]'
    scalarField "$c" O2 0 'type fixedValue; value uniform 0;' 'type fixedValue; value uniform 0.23;' \
        "$io 0; value uniform 0;" '[0 0 0 0 0 0 0]'
    scalarField "$c" N2 1 'type fixedValue; value uniform 0;' 'type fixedValue; value uniform 0.77;' \
        "$io 1; value uniform 1;" '[0 0 0 0 0 0 0]'
    scalarField "$c" Ydefault 0 'type fixedValue; value uniform 0;' 'type fixedValue; value uniform 0;' \
        "$io 0; value uniform 0;" '[0 0 0 0 0 0 0]'
    scalarField "$c" T 2000 'type fixedValue; value uniform 293;' 'type fixedValue; value uniform 293;' \
        "$io 293; value uniform 293;" '[0 0 0 1 0 0 0]'
    scalarField "$c" p 1e5 'type zeroGradient;' 'type zeroGradient;' \
        'type totalPressure; p0 uniform 1e5;' '[1 -1 -2 0 0 0 0]'
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    fuel { type fixedValue; value uniform (0.1 0 0); }\n'
      printf '    air { type fixedValue; value uniform (-0.1 0 0); }\n'
      printf '    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" coefficientWilkeMulticomponentMixture
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    setUp "$WORK/refRelax" coefficientWilkeMulticomponentMixture "$RELAX_END" "$RELAX_PIMPLE" "$RELAX"
    (cd "$WORK/refRelax" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$REF/relax"
    for f in $NAMES; do gzip -9 -n -c "$WORK/refRelax/$RELAX_END/$f" > "$REF/relax/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/wilke" coefficientWilkeMulticomponentMixture
runVela "$WORK/wilke"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/wilke/$END" "$r" "$TOL" $NAMES; then
    echo "PASS counterflow box"
else
    echo "FAIL counterflow box"; fail=1
fi

setUp "$WORK/control" multicomponentMixture
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see Wilke's mixing"; fail=1
else
    echo "PASS must-fail control (multicomponentMixture)"
fi

r="$WORK/reference/relax/$RELAX_END"
mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/relax/$f.gz" > "$r/$f"; done
setUp "$WORK/relax" coefficientWilkeMulticomponentMixture "$RELAX_END" "$RELAX_PIMPLE" "$RELAX"
runVela "$WORK/relax"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/relax/$RELAX_END" "$r" "$TOL" $NAMES; then
    echo "PASS rho relaxation"
else
    echo "FAIL rho relaxation"; fail=1
fi
setUp "$WORK/relaxControl" coefficientWilkeMulticomponentMixture "$RELAX_END" "$RELAX_PIMPLE" 'equations { ".*" 0.7; }'
runVela "$WORK/relaxControl"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/relaxControl/$RELAX_END" "$r" "$TOL" $NAMES > "$WORK/relaxControl/compare.log" 2>&1; then
    cat "$WORK/relaxControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see rho's relaxation"; fail=1
else
    echo "PASS must-fail control (no rho relaxation)"
fi

[ "$fail" = 0 ] && echo "== foundation multicomponentFluid hePsiThermo + Wilke validation: PASS" ||
    { echo "== foundation multicomponentFluid hePsiThermo + Wilke validation: FAIL"; exit 1; }
