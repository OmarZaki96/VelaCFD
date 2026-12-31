#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# Validation gate of OpenFOAM 13's multiphaseEuler module with the refiner
# topology changer: a 3-D bubble column (10x30x4 cells, air injected at the
# bottom into a water column, isothermal laminar phases with drag and
# virtual mass), refined on alpha.air every step (one level, one buffer
# layer), so that cells are refined and unrefined as the bubbles rise.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with the results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/of13EulerRefiner with the meshes.
# What it checks (OpenFOAM 13 rules after a change):
#   - every registered field is mapped (children copy their parent), the
#     phases' divU too (the next alpha solve's dilatation);
#   - each phase's face velocity Uf.<phase> is re-interpolated from the
#     mapped U.<phase> on the faces the change touched;
#   - phaseSystem::correctPhi from those face velocities to the divU0 that
#     preSolve formed before the change, mapped;
#   - on a refining mesh (mesh.dynamic()) ddtCorr takes Sf . Uf0 for the old
#     flux, also on the steps without a change.
# Fields (alpha.air, U.air, U.water, p_rgh) are compared cell by cell matched
# by position (compare_refined.py).
# Must-fail controls: the old flux of the ddtCorr from phi_0
# (VELA_EULER_REFINER_DDTCORR_PHI0=1) and the phases' divU dropped after a
# change (VELA_EULER_REFINER_DIVU=dropped).
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
# Usage: tests/multiphase/of13_euler_refiner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_refiner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_refiner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerRefiner"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_OF13_EULER_REFINER_TOL:-1e-9}
TIMES="0.1 0.2"
FIELDS="alpha.air U.air U.water p_rgh"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir
    local c=$1 ph
    rm -rf "$c"; mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict; cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.15 0 0) (0.15 1 0) (0 1 0) (0 0 0.1) (0.15 0 0.1) (0.15 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 30 4) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((1 5 4 0)); }
    outlet { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict; cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0 );
regions
(
    boxToCell
    {
        box (0 0 -0.1) (0.15 0.701 0.2);
        fieldValues ( volScalarFieldValue alpha.air 0 volScalarFieldValue alpha.water 1 );
    }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict; cat <<'EOF'
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.005;
writeControl adjustableRunTime; writeInterval 0.1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss limitedLinearV 1;
    div(phi,U) Gauss limitedLinearV 1;
    "div\(alphaRhoPhi,(h|e)\)" Gauss upwind;
    div(alphaRhoPhi,K) Gauss upwind;
    div(alphaRhoPhi,(p|rho)) Gauss upwind;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'EOF'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 2; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "pcorr.*" { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict; cat <<'EOF'
topoChanger
{
    type refiner; libs ("libfvMeshTopoChangers.so");
    refineInterval 1; field alpha.air; lowerRefineLevel 0.01; upperRefineLevel 0.99;
    unrefineLevel 10; nBufferLayers 1; maxRefinement 1; maxCells 200000; dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } \
        > "$c/constant/g"
    { header dictionary phaseProperties; cat <<'EOF'
phases (air water);
air
{
    type pureIsothermalPhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 3e-3; p0 1e5; }
    residualAlpha 1e-6;
}
water
{
    type pureIsothermalPhaseModel;
    diameterModel constant;
    constantCoeffs { d 1e-4; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.air 0.7; minPartlyContinuousAlpha.air 0.3;
        minFullyContinuousAlpha.water 0.7; minPartlyContinuousAlpha.water 0.3;
    }
}
surfaceTension { air_water { type constant; sigma 0.07; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer; cat <<'EOF'
drag
{
    air_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_air { type SchillerNaumann; }
}
virtualMass
{
    air_dispersedIn_water { type constantCoefficient; Cvm 0.5; }
    water_dispersedIn_air { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    for ph in air water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    { header dictionary physicalProperties.air; cat <<'EOF'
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
    { header dictionary physicalProperties.water; cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4195; hf 0; }
    transport { mu 3.645e-4; Pr 2.289; }
}
EOF
    } > "$c/constant/physicalProperties.water"
    field "$c/0/alpha.air" volScalarField "[0 0 0 0 0 0 0]" "uniform 1" "type fixedValue; value uniform 0.5;" \
        "type inletOutlet; phi phi.air; inletValue uniform 1; value uniform 1;" "type zeroGradient;"
    field "$c/0/alpha.water" volScalarField "[0 0 0 0 0 0 0]" "uniform 0" "type fixedValue; value uniform 0.5;" \
        "type inletOutlet; phi phi.water; inletValue uniform 0; value uniform 0;" "type zeroGradient;"
    field "$c/0/U.air" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0.1 0)" "type fixedValue; value uniform (0 0.1 0);" \
        "type pressureInletOutletVelocity; phi phi.air; value \$internalField;" "type fixedValue; value uniform (0 0 0);"
    field "$c/0/U.water" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" "type fixedValue; value uniform (0 0 0);" \
        "type pressureInletOutletVelocity; phi phi.water; value \$internalField;" "type fixedValue; value uniform (0 0 0);"
    for ph in air water; do
        field "$c/0/T.$ph" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" "type fixedValue; value uniform 300;" \
            "type inletOutlet; phi phi.$ph; inletValue uniform 300; value uniform 300;" "type zeroGradient;"
    done
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type calculated; value \$internalField;" \
        "type calculated; value \$internalField;" "type calculated; value \$internalField;"
    field "$c/0/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type fixedFluxPressure; value \$internalField;" \
        "type prghPressure; p \$internalField; value \$internalField;" "type fixedFluxPressure; value \$internalField;"
}

prepare() {  # dir tool-prefix
    (cd "$1" && $2 blockMesh > log.blockMesh 2>&1 && $2 setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref"
    prepare "$WORK/ref" ""
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/$t/polyMesh"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
        for f in $MESH; do
            src="$WORK/ref/constant/polyMesh/$f"
            for s in $(ls "$WORK/ref" | grep -E '^[0-9.]+$' | sort -g); do  # the newest written at or before t
                if [ "$(echo "$s <= $t" | bc)" = 1 ] && [ -f "$WORK/ref/$s/polyMesh/$f" ]; then
                    src="$WORK/ref/$s/polyMesh/$f"
                fi
            done
            gzip -9 -n -c "$src" > "$REF/$t/polyMesh/$f.gz"
        done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref/log.foamRun" > "$REF/changes.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r/constant"
for t in $TIMES; do
    mkdir -p "$r/$t/polyMesh"
    for f in $FIELDS; do gunzip -c "$REF/$t/$f.gz" > "$r/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
done

runCase() {  # dir [VAR=value]: VelaCFD's run, 0 when it matches the reference
    local c=$1 t ok=0
    setUp "$c"
    prepare "$c" "$BUILD/vela"
    (cd "$c" && env ${2:+"$2"} "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
    grep -E "^(Refined|Unrefined) " "$c/log.vela" > "$c/changes.txt" || true
    if ! cmp -s "$REF/changes.txt" "$c/changes.txt"; then
        echo "  $(basename "$c"): refinement history differs from OpenFOAM 13's:"
        diff "$REF/changes.txt" "$c/changes.txt" | head -n 6
        ok=1
    fi
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$r" "$t" "$c" "$t" "$TOL" $FIELDS || ok=1
    done
    return $ok
}

fail=0
grep -q "Unrefined" "$REF/changes.txt" || { echo "  the reference has no unrefinement"; fail=1; }
if runCase "$WORK/case"; then
    echo "PASS bubble column with the refiner ($(wc -l < "$REF/changes.txt") mesh changes)"
else
    echo "FAIL bubble column with the refiner"; fail=1
fi
for control in VELA_EULER_REFINER_DDTCORR_PHI0=1 VELA_EULER_REFINER_DIVU=dropped; do
    if runCase "$WORK/control-${control%%=*}" "$control" > "$WORK/control-${control%%=*}.log" 2>&1; then
        echo "FAIL control $control matched (the gate cannot see it)"; fail=1
    else
        echo "PASS control $control departs"
    fi
done

[ "$fail" = 0 ] && echo "== OpenFOAM 13 multiphaseEuler refiner validation: PASS" ||
    { echo "== OpenFOAM 13 multiphaseEuler refiner validation: FAIL"; exit 1; }
