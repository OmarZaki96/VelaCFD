#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 coal parcels (multicomponentFluid with the
# clouds fvModel, a reactingMultiphaseCloud) against results OpenFOAM 13's
# foamRun computed for them, stored gzipped in
# tests/lagrangian/data/foundationCoal (CI has no OpenFOAM 13).
#
# The case: a 0.1 m box of air at 1200 K (5 x 5 x 5 cells, the front and
# back symmetry planes), laminar, gravity, three coal parcels (manual
# injection, 100 um, 900 K, the simplifiedSiwek composition: CH4 H2 CO2
# volatiles, H2O liquid, ash and C solid), two-way coupled, RanzMarshall
# heat transfer with the Bird correction, liquidEvaporation,
# constantRateDevolatilisation (A0 2000 1/s, so the volatiles are gone in
# 5 steps and the char starts to burn) and
# COxidationKineticDiffusionLimitedRate, 20 steps of 0.1 ms.
# Case coal: as above. OpenFOAM 13's universal gas constant (its own NA,
# 6.02214e23) in the devolatilisation's Bird correction and the char
# oxidation rate (Vela used the ESI value: the burn rate 5e-6 off per step).
# Case nodevol: devolatilisationModel none. OpenFOAM 13/14 set canCombust
# for NoDevolatilisation, so the char burns from the first step (the ESI
# versions return before it, and Vela never burned it).
# Case restart: the coal case restarted at step 10 from OpenFOAM 13's own
# output written with writePrecision 6 (stored with the reference; the
# reference is OpenFOAM 13 restarted from it): the
# phase fractions read back do not sum to 1, and the parcel's new mass is
# the sum of the phases' new masses (updateMassFractions), not the old mass
# less the losses.
# Must-fail control: the coal case with the parcels' T0 900 -> 900.1.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/lagrangian/foundation_coal_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_coal_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_coal_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationCoal"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_FCOAL_TOL:-1e-9}
U_TOL=${VELA_FCOAL_U_TOL:-3e-8}
CLOUD_TOL=${VELA_FCOAL_CLOUD_TOL:-1e-9}
END=0.002
HALF=0.001
GAS="T p rho CH4 H2 CO2 H2O O2"
CLOUD_FIELDS="U,d,T,rho,nParticle,age,YC(s),Ysolid"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims value walls-type
    { header "$2" "$(basename "$1")"
      cat <<EOF
dimensions $3;
internalField uniform $4;
boundaryField
{
    walls { $5 }
    "(back|front)" { type symmetryPlane; }
}
EOF
    } > "$1"
}

setUp() {  # dir T0 kind (coal|nodevol|restart)
    local c=$1 t0=$2 kind=$3 devol=constantRateDevolatilisation prec=17 wi=20
    [ "$kind" = nodevol ] && devol=none
    [ "$kind" = restart ] && wi=10
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (5 5 5) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((3 7 6 2) (1 5 4 0) (0 4 7 3) (2 6 5 1)); }
    back { type symmetryPlane; faces ((0 3 2 1)); }
    front { type symmetryPlane; faces ((4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multicomponentFluid;
startFrom latestTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl timeStep; writeInterval $wi;
writeFormat ascii; writePrecision $prec; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(phi,Yi_h) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(Yi|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'
    } > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (N2 O2 CH4 H2 CO2 H2O);
defaultSpecie N2;
N2
{
    specie { molWeight 28.0134; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053);
        lowCpCoeffs (3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44485e-12 -1020.9 3.95037);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
O2
{
    specie { molWeight 31.9988; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.28254 0.00148309 -7.57967e-07 2.09471e-10 -2.16718e-14 -1088.46 5.45323);
        lowCpCoeffs (3.78246 -0.00299673 9.8473e-06 -9.6813e-09 3.24373e-12 -1063.94 3.65768);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
CH4
{
    specie { molWeight 16.043; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (0.0748515 0.0133909 -5.73286e-06 1.22293e-09 -1.01815e-13 -9468.34 18.4373);
        lowCpCoeffs (5.14988 -0.013671 4.91801e-05 -4.84743e-08 1.66694e-11 -10246.6 -4.6413);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
H2
{
    specie { molWeight 2.01594; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.33728 -4.94025e-05 4.99457e-07 -1.79566e-10 2.00255e-14 -950.159 -3.20502);
        lowCpCoeffs (2.34433 0.00798052 -1.94782e-05 2.01572e-08 -7.37612e-12 -917.935 0.68301);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
CO2
{
    specie { molWeight 44.01; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.85746 0.00441437 -2.21481e-06 5.2349e-10 -4.72084e-14 -48759.2 2.27164);
        lowCpCoeffs (2.35677 0.0089846 -7.12356e-06 2.45919e-09 -1.437e-13 -48372 9.90105);
    }
    transport { As 1.67212e-06; Ts 170.6; }
}
H2O
{
    specie { molWeight 18.0153; }
    thermodynamics
    {
        Tlow 0; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.03399 0.00217692 -1.64073e-07 -9.7042e-11 1.68201e-14 -30004.3 4.96677);
        lowCpCoeffs (4.19864 -0.00203643 6.5204e-06 -5.48797e-09 1.77198e-12 -30293.7 -0.849032);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
liquids { H2O; }
solids
{
    C { rho 2010; Cp 710; kappa 0.04; hf 0; emissivity 1.0; }
    ash;
}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary fvModels
      cat <<'EOF'
buoyancyForce { type buoyancyForce; }
clouds { type clouds; libs ("liblagrangianParcel.so"); }
EOF
    } > "$c/constant/fvModels"
    { header vectorField cloudPositions
      echo '((0.05 0.06 0.005) (0.03 0.05 0.005) (0.07 0.08 0.005))'
    } > "$c/constant/cloudPositions"
    { header dictionary cloudProperties
      cat <<EOF
type reactingMultiphaseCloud;
solution
{
    coupled true; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    sourceTerms { schemes { rho explicit 1; U explicit 1; Yi explicit 1; h explicit 1; radiation explicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; mu cell; T cell; Cp cell; kappa cell; p cell; }
    integrationSchemes { U Euler; T analytical; }
}
constantProperties
{
    rho0 1000; T0 $t0; Cp0 4187; TDevol 400; LDevol 0; hRetentionCoeff 1; constantVolume true;
}
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type manualInjection; massTotal 1.5e-9; uniformParcelSize volume; SOI 0;
            positionsFile "cloudPositions"; U0 (0 -0.5 0);
            sizeDistribution { type fixedValue; value 100e-06; }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    heatTransferModel RanzMarshall;
    compositionModel singleMixtureFraction;
    phaseChangeModel liquidEvaporation;
    devolatilisationModel $devol;
    stochasticCollisionModel none;
    surfaceReactionModel COxidationKineticDiffusionLimitedRate;
    surfaceFilmModel none;
    radiation off;
    standardWallInteractionCoeffs { type rebound; e 1; mu 0; }
    RanzMarshallCoeffs { BirdCorrection true; }
    singleMixtureFractionCoeffs
    {
        phases
        (
            gas { CH4 0.604; H2 0.099; CO2 0.297; }
            liquid { H2O 1; }
            solid { ash 0.136304; C 0.863696; }
        );
        YGasTot0 0.211; YLiquidTot0 0.026; YSolidTot0 0.763;
    }
    liquidEvaporationCoeffs { enthalpyTransfer enthalpyDifference; activeLiquids (H2O); }
    constantRateDevolatilisationCoeffs { volatileData ((CH4 2000) (H2 2000) (CO2 2000)); residualCoeff 0.001; }
    COxidationKineticDiffusionLimitedRateCoeffs { Sb 1; C1 5.0E-12; C2 0.002; E 7.9E+07; }
}
cloudFunctions {}
EOF
    } > "$c/constant/cloudProperties"
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 1200 'type zeroGradient;'
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' '(0 0 0)' 'type noSlip;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 100000 'type fixedFluxPressure; value uniform 100000;'
    local s y
    for s in N2 O2 CH4 H2 CO2 H2O; do
        y=0; [ "$s" = N2 ] && y=0.77; [ "$s" = O2 ] && y=0.23
        field "$c/0/$s" volScalarField '[0 0 0 0 0 0 0]' "$y" 'type zeroGradient;'
    done
}

store() {  # time-dir reference-dir: the gas fields and the parcels
    local f
    mkdir -p "$2/lagrangian/cloud"
    for f in $GAS U; do gzip -9 -c "$1/$f" > "$2/$f.gz"; done
    for f in positions $(echo "$CLOUD_FIELDS" | tr , ' ') origId; do
        gzip -9 -c "$1/lagrangian/cloud/$f" > "$2/lagrangian/cloud/$f.gz"
    done
}

CASES=${VELA_FCOAL_CASES:-coal nodevol restart}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"; mkdir -p "$REF/$k"
        setUp "$WORK/$k" 900 "$k"
        if [ "$k" = restart ]; then
            # Step 10 written with writePrecision 6, then OpenFOAM restarts
            # from it (startFrom latestTime) and writes step 20 in full.
            sed -i "s/writePrecision 17;/writePrecision 6;/; s/endTime $END;/endTime $HALF;/" "$WORK/$k/system/controlDict"
            (cd "$WORK/$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun0 2>&1) ||
                { echo "OpenFOAM failed for $k"; exit 1; }
            sed -i "s/writePrecision 6;/writePrecision 17;/; s/endTime $HALF;/endTime $END;/" "$WORK/$k/system/controlDict"
        fi
        (cd "$WORK/$k" && { [ -d constant/polyMesh ] || blockMesh > log.blockMesh 2>&1; } && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $k"; exit 1; }
        store "$WORK/$k/$END" "$REF/$k/$END"
        if [ "$k" = restart ]; then
            # OpenFOAM's own written restart time (precision 6), all of it.
            (cd "$WORK/$k" && tar -cf - --sort=name --owner=0 --group=0 --mtime=@0 "$HALF") | gzip -9 -n > "$REF/$k/half.tar.gz"
        fi
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM"))"
    exit 0
fi

compare() {  # reference-case vela-time-dir
    local ref=$WORK/reference/$1 ok=0 f
    rm -rf "${ref:?}"; mkdir -p "$ref/lagrangian/cloud"
    for f in "$REF/$1/$END"/*.gz; do gunzip -c "$f" > "$ref/$(basename "$f" .gz)"; done
    for f in "$REF/$1/$END"/lagrangian/cloud/*.gz; do gunzip -c "$f" > "$ref/lagrangian/cloud/$(basename "$f" .gz)"; done
    python3 "$FIELDS" "$2" "$ref" "$TOL" $GAS || ok=1
    python3 "$FIELDS" "$2" "$ref" "$U_TOL" U || ok=1
    python3 "$CLOUD" "$ref/lagrangian/cloud" "$2/lagrangian/cloud" "$CLOUD_TOL" "$CLOUD_FIELDS" || ok=1
    return $ok
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for k in $CASES; do
    setUp "$WORK/$k" 900 "$k"
    if [ "$k" = restart ]; then
        # Restart from OpenFOAM 13's written step 10.
        (cd "$WORK/$k" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && tar -xzf "$REF/$k/half.tar.gz" &&
            "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $k"; tail -20 "$WORK/$k/log.vela"; exit 1; }
    else
        runVela "$WORK/$k"
    fi
    if compare "$k" "$WORK/$k/$END" > "$WORK/$k/compare.log" 2>&1; then
        cat "$WORK/$k/compare.log"; echo "PASS $k"
    else
        cat "$WORK/$k/compare.log"; echo "FAIL $k"; fail=1
    fi
done

setUp "$WORK/control" 900.1 coal
runVela "$WORK/control"
if compare coal "$WORK/control/$END" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the parcels' injection temperature"; fail=1
else
    echo "PASS must-fail control (T0 900 -> 900.1)"
fi

[ "$fail" = 0 ] && echo "== foundation coal validation: PASS" || { echo "== foundation coal validation: FAIL"; exit 1; }
