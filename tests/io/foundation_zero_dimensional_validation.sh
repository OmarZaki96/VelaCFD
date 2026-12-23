#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's zeroDimensionalFixedPressure (fvModel and
# fvConstraint pair) and adjustTimeStepToChemistry function object against
# stored OpenFOAM 13 results: a one-cell multicomponentFluid reactor (all
# patches empty) of A, B and inert N2 with one exothermic step A = B
# (EulerImplicit chemistry), whose pressure follows a table from 1 bar to
# 1.5 bar in 1 ms. The constraint's mass source keeps p on the table and is
# written as zeroDimensionalFixedPressure:source; the time step follows
# OpenFOAM 13's foamRun rule (at most 1.2 times the last step, limited by
# the chemistry's time scale and maxDeltaT).
# Tolerance 1e-9 (T, A, B relative to their change from the initial values).
# Must-fail control: end pressure 1.5 bar -> 1.515 bar.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_zero_dimensional_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_zero_dimensional_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_zero_dimensional_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationZeroDimensional"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ZERO_DIMENSIONAL_TOL:-1e-9}
END=0.001
NAMES="p T@1000 A@0.2 B@0.2 N2 zeroDimensionalFixedPressure:source"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims value
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField { walls { type empty; } }\n' "$3" "$4"
    } > "$1"
}

setUp() {  # dir [end pressure]
    local c=$1 pEnd=${2:-1.5e5}
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices ((0 0 0) (0.01 0 0) (0.01 0.01 0) (0 0.01 0) (0 0 0.01) (0.01 0 0.01) (0.01 0.01 0.01) (0 0.01 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (1 1 1) simpleGrading (1 1 1));
boundary
(
    walls { type empty; faces ((0 3 2 1) (4 5 6 7) (0 1 5 4) (2 3 7 6) (0 4 7 3) (1 2 6 5)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" 1e5
    field "$c/0/T" volScalarField "[0 0 0 1 0 0 0]" 1000
    field "$c/0/U" volVectorField "[0 1 -1 0 0 0 0]" "(0 0 0)"
    field "$c/0/A" volScalarField "[0 0 0 0 0 0 0]" 0.3
    field "$c/0/B" volScalarField "[0 0 0 0 0 0 0]" 0
    field "$c/0/N2" volScalarField "[0 0 0 0 0 0 0]" 0.7
    field "$c/0/Ydefault" volScalarField "[0 0 0 0 0 0 0]" 0
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
defaultSpecie N2;
species (A B N2);
A
{
    specie { molWeight 40; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (5.4 2e-4 0 0 0 0 4);
        lowCpCoeffs (5.4 2e-4 0 0 0 0 4);
    }
    transport { As 1.67e-6; Ts 170; }
}
B
{
    specie { molWeight 40; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (5.9 2e-4 0 0 0 -2000 5);
        lowCpCoeffs (5.9 2e-4 0 0 0 -2000 5);
    }
    transport { As 1.67e-6; Ts 170; }
}
N2
{
    specie { molWeight 28; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.6 1e-4 0 0 0 -1050 3);
        lowCpCoeffs (3.6 1e-4 0 0 0 -1050 3);
    }
    transport { As 1.4e-6; Ts 107; }
}
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary chemistryProperties
      cat <<'EOF2'
chemistryType { solver EulerImplicit; }
chemistry on;
initialChemicalTimeStep 1e-6;
EulerImplicitCoeffs { cTauChem 1; equilibriumRateLimiter off; }
reactions
{
    step { type irreversibleArrhenius; reaction "A = B"; A 2e6; beta 0; Ta 9000; }
}
EOF2
    } > "$c/constant/chemistryProperties"
    { header dictionary combustionProperties; echo "combustionModel laminar;"; } > "$c/constant/combustionProperties"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$c/constant/momentumTransport"
    { header dictionary fvModels; echo "fixedPressure { type zeroDimensionalFixedPressure; }"; } > "$c/constant/fvModels"
    { header dictionary fvConstraints
      printf 'fixedPressure { type zeroDimensionalFixedPressure; pressure table ((0 1e5) (0.001 %s)); }\n' "$pEnd"
    } > "$c/system/fvConstraints"
    { header dictionary controlDict
      cat <<'EOF2'
solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.001;
deltaT 1e-6; maxDeltaT 5e-5; adjustTimeStep yes;
writeControl adjustableRunTime; writeInterval 0.0005;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
functions { chemistryStep { type adjustTimeStepToChemistry; } }
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; "div\(phi,.*\)" Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }
    "(U|h|Yi).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0; }
EOF2
    } > "$c/system/fvSolution"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in p T A B N2; do cp "$WORK/ref/$END/$f" "$REF/$f"; done
    cp "$WORK/ref/$END/zeroDimensionalFixedPressure:source" "$REF/source"  # no ':' in the repository
    grep "^deltaT = " "$WORK/ref/log.foamRun" | awk '{print $3}' > "$REF/deltaT"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END" "$WORK/reference" "$TOL" $NAMES || return 1
    # The time steps (OpenFOAM writes them with 6 digits).
    grep "^deltaT = " "$1/log.vela" | awk '{printf "%.6g\n", $3}' > "$1/deltaT"
    awk '{printf "%.6g\n", $1}' "$REF/deltaT" | cmp -s - "$1/deltaT" ||
        { echo "time steps differ from OpenFOAM 13's"; return 1; }
}

rm -rf "$WORK/reference"
mkdir -p "$WORK/reference"
for f in p T A B N2; do cp "$REF/$f" "$WORK/reference/$f"; done
cp "$REF/source" "$WORK/reference/zeroDimensionalFixedPressure:source"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS zero-dimensional reactor"; else echo "FAIL zero-dimensional reactor"; fail=1; fi
setUp "$WORK/control" 1.515e5
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (end pressure 1.5 -> 1.515 bar)"
fi
[ "$fail" = 0 ] && echo "== foundation zero-dimensional validation: PASS" ||
    { echo "== foundation zero-dimensional validation: FAIL"; exit 1; }
