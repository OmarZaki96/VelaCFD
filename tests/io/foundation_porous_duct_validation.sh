#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's transient `solver fluid` PIMPLE controls
# against stored OpenFOAM 13 results: a coarse duct (30 x 5 x 5 cells, the
# middle third a DarcyForchheimer porosityForce zone) of hePsiThermo air
# (internal energy), a massFlowRate inlet with a turbulentBL profile,
# kEpsilon, a limitPressure fvConstraint that never clips, and the
# angledDuct PIMPLE settings: consistent, simpleRho, transportCorrectionFinal
# no, equation and field relaxation factors without Final variants, and an
# outerCorrectorResidualControl (relTol 0.05) that ends the outer loop
# early. 3 steps with tight linear solvers. This checks OpenFOAM 13's
# corrector order (rho = thermo.rho relaxed at the start, rhoEqn kept,
# thermo.rho again only with simpleRho or when p was clipped), the final
# iteration's relaxation falling back to the plain factors, and the corrector
# convergence control (the outer iterations each step takes must agree).
# Vela and OpenFOAM 13 agree to about 1e-10; tolerance 1e-7.
# Must-fail control: Darcy coefficient 5e5 -> 5.05e5.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_porous_duct_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_porous_duct_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_porous_duct_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPorousDuct"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_POROUS_DUCT_TOL:-1e-7}
END=0.03
NAMES="U p T@293 rho phi k epsilon nut alphat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir darcy
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0) (0.1 0 0) (0.2 0 0) (0.3 0 0)
    (0 0.05 0) (0.1 0.05 0) (0.2 0.05 0) (0.3 0.05 0)
    (0 0 0.05) (0.1 0 0.05) (0.2 0 0.05) (0.3 0 0.05)
    (0 0.05 0.05) (0.1 0.05 0.05) (0.2 0.05 0.05) (0.3 0.05 0.05)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (10 5 5) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) porosity (10 5 5) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (10 5 5) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 12 4)); }
    outlet { type patch; faces ((3 7 15 11)); }
    walls
    {
        type wall;
        faces
        (
            (0 1 9 8) (1 2 10 9) (2 3 11 10) (4 12 13 5) (5 13 14 6) (6 14 15 7)
            (0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)
        );
    }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind; div(phi,e) bounded Gauss upwind;
    div(phi,(p|rho)) bounded Gauss upwind; div(phi,K) bounded Gauss linear;
    div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "rho.*" { solver diagonal; }
    "(U|e|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 20;
    nCorrectors 1;
    nNonOrthogonalCorrectors 0;
    consistent yes;
    simpleRho yes;
    transportCorrectionFinal no;
    outerCorrectorResidualControl
    {
        "(U|k|epsilon)" { relTol 0.05; tolerance 1e-12; }
    }
}
relaxationFactors
{
    fields { p 1; rho 0.95; }
    equations { U 0.9; e 0.7; "(k|epsilon)" 0.8; }
}
EOF2
    } > "$c/system/fvSolution"
    { header dictionary fvConstraints
      printf 'limitp { type limitPressure; minFactor 0.9; maxFactor 1.5; }\n'
    } > "$c/system/fvConstraints"
    { header dictionary fvModels
      cat <<EOF2
porosity
{
    type porosityForce;
    porosityForceCoeffs
    {
        cellZone porosity;
        type DarcyForchheimer;
        d ($2 $2 $2);
        f (0 0 0);
        coordinateSystem
        {
            type cartesian;
            origin (0 0 0);
            coordinateRotation { type axesRotation; e1 (1 0 0); e3 (0 0 1); }
        }
    }
}
EOF2
    } > "$c/constant/fvModels"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; hf 0; }
    transport { mu 1.82e-05; Pr 0.71; }
}
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'type flowRateInletVelocity; massFlowRate constant 0.01; profile turbulentBL; rhoInlet 1; value uniform (0 0 0);' \
        'type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);' 'type noSlip;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' 'type zeroGradient;' \
        'type fixedValue; value uniform 1e5;' 'type zeroGradient;'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 293' 'type fixedValue; value uniform 293;' \
        'type inletOutlet; inletValue uniform 293; value uniform 293;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.01' \
        'type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.01;' \
        'type inletOutlet; inletValue uniform 0.01; value uniform 0.01;' 'type kqRWallFunction; value uniform 0.01;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.1' \
        'type turbulentMixingLengthDissipationRateInlet; mixingLength 0.005; value uniform 0.1;' \
        'type inletOutlet; inletValue uniform 0.1; value uniform 0.1;' 'type epsilonWallFunction; value uniform 0.1;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type compressible::alphatWallFunction; value uniform 0;'
}

# The outer iterations of the converged time steps ("PIMPLE: Converged in N
# iterations", any case), in order.
converged() { grep -oiE 'converged in [0-9]+ iterations' "$1" | tr '[:upper:]' '[:lower:]' || true; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 5e5
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    converged "$WORK/ref/log.foamRun" > "$REF/converged.txt"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/$f.gz" > "$r/$f"; done
fail=0
setUp "$WORK/case" 5e5
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS porous duct (fluid PIMPLE controls)"
else
    echo "FAIL porous duct (fluid PIMPLE controls)"; fail=1
fi
if [ -s "$REF/converged.txt" ] && diff <(converged "$WORK/case/log.vela") "$REF/converged.txt"; then
    echo "PASS outer corrector convergence ($(wc -l < "$REF/converged.txt") converged step(s))"
else
    echo "FAIL outer corrector convergence (Vela left, OpenFOAM 13 right)"; fail=1
fi
setUp "$WORK/control" 5.05e5
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the Darcy coefficient"; fail=1
else
    echo "PASS must-fail control (Darcy coefficient 5e5 -> 5.05e5)"
fi
[ "$fail" = 0 ] && echo "== foundation porous duct validation: PASS" ||
    { echo "== foundation porous duct validation: FAIL"; exit 1; }
