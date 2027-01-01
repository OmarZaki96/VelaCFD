#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM Foundation (OpenFOAM 13) multicomponentFluid
# cases with the clouds fvModel (constant/cloudProperties, `type
# reactingCloud`). OpenFOAM v1912, which CI installs, differs from OpenFOAM
# 13 here (parcel injection without an injection move, deferred parcels,
# uniformParcelSize, unity-Lewis species diffusion, the gravity of the
# buoyancyForce fvModel on p without p_rgh, the viscous stress form), so the
# cases are compared with results OpenFOAM 13's foamRun computed for them,
# stored gzipped in tests/lagrangian/data/foundationClouds.
#
# Case drops (after the parcelInBox tutorial): a 0.1 m box of hot air
# (473 K, 1% water vapour, 5 x 5 x 5 cells), laminar, gravity, three water
# droplets (manualInjection, 100 um, 350 K, 0.5 m/s downwards; one starts
# 5 mm above the floor and rebounds), two-way coupled (rho, U, Yi, h
# explicit), RanzMarshall heat transfer and liquidEvaporation, 20 steps of
# 1 ms. The gas fields and the parcels are compared.
# Case patch: a 0.2 x 0.05 x 0.05 m channel (8 x 4 x 3 cells) with the
# same gas and droplets injected through the inlet patch from 2 ms
# (patchInjection, 2500 parcels/s, 2e-6 kg/s, 1 m/s, tabulatedDensity sizes
# with Q 3): OpenFOAM 13's random stream (one generator per cloud, a child
# generator per size distribution), the face-triangle sampling of the patch,
# the deferred parcel counts and parcels starting part way through the step.
# Case two: the drops box made 2-D (one cell deep, front and back empty)
# and turbulent (kEpsilon, stochasticDispersionRAS: OpenFOAM 13 keeps the
# turbulent velocity in the plane), with a second cloud of the clouds
# fvModel, `dust` (thermoCloud, three CaCO3 particles at rest): OpenFOAM
# 13 evolves the clouds in list order with one particle counter, and a
# thermoCloud parcel's Cp becomes that of the carrier's FIRST solid (here
# C) after its first step.
# Case mass: the patch case with two massSource fvModels: a square pulse
# of 1e-5 kg/s into one cell (from 4 to 14 ms; U, T and the species from
# their uniformInletOutlet source conditions) and a constant 5e-6 kg/s sink
# over the last two cell columns (uniformInletOutlet, internal and
# uniformFixedValue conditions): OpenFOAM 13's field sources, the energy of
# the source temperature and mass fractions, and the mass in the continuity
# and pressure equations.
# Case spray: the drops box with a sprayCloud (SprayParcel liquid
# properties at the cell pressure, ReitzDiwakar breakup) fed by two
# coneInjection models: a disc nozzle with flowRateAndDischarge velocity, a
# table flowRateProfile (OpenFOAM 13's table integral) and RosinRammler
# sizes, and a point nozzle from 1.5 ms with constant velocity and a fixed
# size (each topoChange and disc position locates with a particle, which
# takes an id). The carrier's viscous coefficient is rho*(mu/rho of the
# thermo), which differs from mu in the evaporating cells.
# Case semi: the spray case with rho, U, Yi and h semiImplicit: OpenFOAM
# 13's Sp(neg(S) S/psi, psi) + pos0(S) S mass source in the continuity and
# pressure equations, and the enthalpy source with thermo.Cp() as the last
# thermo.correct() left it (before the species solve).
# Case sprayRestart: the spray case restarted from OpenFOAM 13's own output
# at 10 ms (stored as written, fields and parcels): OpenFOAM 13's
# SprayParcel files (no user field) and the injector index OpenFOAM 13 gives
# each new parcel (checkParcelProperties: the injection model's index).
# Decomposed cases (mpirun -parallel; MPIRUN overrides the launcher):
# patchPar, the patch case on 2 processors (1 2 1), the inlet patch split
# between them, and sprayPar, the spray case on 4 (2 2 1). OpenFOAM 13
# seeds each processor's generators with (UINT64_MAX/nProcs)*myProcNo added,
# draws the patch's area fraction and the disc positions on the master
# only (globalScalar01), samples positions and sizes on the processor that
# injects, gives each processor its own particle ids and sums the parcels'
# mass over the processors for the particle numbers. The gas fields
# (reconstructed) and each processor's parcels are compared with stored
# OpenFOAM 13 -parallel results.
# Case steady: the patch case with local time stepping (localEuler,
# maxDeltaT 1 ms), kEpsilon and a steady cloud (transient no, calcFrequency
# 2) with stochasticDispersionRAS: OpenFOAM 13's steady injection (the
# parcels of one second, no deferred counts), the cloud evolved only every
# calcFrequency steps (write times are not special), its state stored and
# restored around each evolve (the injectors, with their size
# distributions' generators, go back to their stored state; the cloud's
# generator and standard normal carry on), the dispersion draws from the
# cloud's generator and standard normal, and multicomponentFluid's time
# scale (no heat release scale with alphaTemp 1). The gas fields and k,
# epsilon are compared (a steady cloud keeps no parcels).
# Case cone: the steady case with two coneInjection models (a point with
# constantVelocity and an SOI that a steady cloud ignores, a disc with
# flowRateAndDischarge, both with the parcels and mass of one second).
# Case conePar: the same on 2 processors, stopped halfway and restarted.
# Case steadyState: the steady case with steadyState time derivatives
# (bounded upwind, equations relaxed by 0.7, p by 0.3): OpenFOAM 13's
# steady PIMPLE iteration (no density equation, the pressure corrector from
# the relaxed thermodynamic density, adjustPhi, p limited after the
# velocity correction, then rho = thermo.rho relaxed), gravity only through
# the buoyancyForce fvModel, an open outlet and no dispersion.
# Case lookup: the patch channel with reactingLookupTableInjection (three
# injectors near the outlet from 2 ms, 600 parcels/s each, randomise):
# OpenFOAM 13's parcel count (injectors times the parcelsPerSecond integral,
# the remainder deferred) and mass (the injectors' mDot), the injector of
# each position drawn by sampleAB<label> from the cloud's generator while
# the properties take parcelI*n/nParcels; patchPostProcessing on the
# outlet (parcels leave) and the inlet (none: OpenFOAM 13 still writes the
# parcel property header), facePostProcessing on a createZones zone of the
# outlet faces (OpenFOAM 13's legacy VTK surface, ASCII by default). Its
# postProcessing files must be identical. particleTracks (every 2nd face
# hit of each parcel): OpenFOAM 13's cloudTracks samples of a reacting
# cloud (barycentric positions, no mass0), in the same order.
# Case rad: the drops case with the radiation fvModel (P1, a grey gas with
# absorptivity and emissivity 0.5, Marshak walls; the cloud's radiation
# off): the reacting solver's set-up and the parcel solver both make the
# radiation model, and the parcel solver's must replace the first's qr in
# the field registry (Vela crashed at the first time step before).
# Case critical: n-heptane spray parcels at the fuel's critical temperature
# (see criticalCase): OpenFOAM 13/14's small and rootVSmall (the machine
# epsilon and sqrt of the smallest double) in the parcel integrators and
# the liquid heat capacity.
# Case baffle: the drops box with a cyclic baffle across it at y = 0.04
# (createZones + createBaffles, coincident halves) and two droplets
# starting just above it: OpenFOAM 13's crossCyclic (the other half's
# face, the tet point counted from its other end, reflected coordinates)
# and cellPoint U across the baffle. Decomposed: bafflePar on 2
# processors (2 1 1, the baffle split beside the cut) and baffleCut on 5
# (1 5 1, the cut along the baffle: processorCyclic patches the parcels
# cross and whose points the interpolation shares).
# Must-fail control: the drops case with the droplets' T0 350 -> 350.1.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/lagrangian/foundation_clouds_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_clouds_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_clouds_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationClouds"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_FCLOUD_TOL:-1e-9}
# U: velocities near 1e-5 m/s in still cells carry the round-off of the
# 1e5 Pa pressure (solved to 1e-14 relative); the drops case moves by 1e-8
# when only the ddtCorr SMALL changes (1e-15 vs OpenFOAM 13's DBL_EPSILON).
U_TOL=${VELA_FCLOUD_U_TOL:-3e-8}
CLOUD_TOL=${VELA_FCLOUD_CLOUD_TOL:-1e-9}
# Parcel Cp is Cp(T0) at the start of the parcel's last tracking sub-step
# (OpenFOAM 13 ThermoParcel::calc), so it moves with where a face crossing
# splits the step: a crossing that 1e-12 of carrier round-off moves across
# the step's end changes Cp by up to 1e-5 relative while T, d and the
# position stay at round-off. Cp is compared to CP_TOL.
CP_TOL=${VELA_FCLOUD_CP_TOL:-1e-4}
SS_TOL=${VELA_FCLOUD_SS_TOL:-2e-7}
SS_U_TOL=${VELA_FCLOUD_SS_U_TOL:-1e-6}
END=0.02
STEADY_END=8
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
    "(inlet|outlet)" { type zeroGradient; }
    "baffle.*" { type cyclic; }
}
EOF
    } > "$1"
}

injection() {  # kind
    if [ "$1" = spray ]; then
        cat <<'EOF'
        disc
        {
            type coneInjection; SOI 0; massTotal 2e-6; uniformParcelSize volume;
            injectionMethod disc; flowType flowRateAndDischarge; dInner 2e-4; dOuter 1e-3;
            duration 0.01; position (0.0512 0.0731 0.0043); direction (0.1 -1 0.05);
            parcelsPerSecond 2300; Cd constant 0.9; thetaInner constant 5; thetaOuter constant 25;
            flowRateProfile table ((0 0.2) (0.003 1) (0.0071 0.8) (0.01 0) (1 0));
            sizeDistribution { type RosinRammler; Q 3; min 2e-05; max 0.00015; d 8e-05; n 3; }
        }
        point
        {
            type coneInjection; SOI 0.0015; massTotal 5e-7; uniformParcelSize volume;
            injectionMethod point; flowType constantVelocity; Umag constant 0.8;
            duration 0.008; position (0.0271 0.0623 0.0041); direction (0 -1 0);
            parcelsPerSecond 1500; thetaInner constant 0; thetaOuter constant 20;
            sizeDistribution { type fixedValue; value 6e-05; }
        }
EOF
    elif [ "$1" = cone ]; then
        cat <<'EOF'
        point
        {
            type coneInjection; SOI 3; massFlowRate 1e-6; uniformParcelSize volume;
            injectionMethod point; flowType constantVelocity; Umag constant 3;
            duration 1000; position (0.031 0.0273 0.0241); direction (1 0.3 0.1);
            parcelsPerSecond 60; thetaInner constant 0; thetaOuter constant 25; flowRateProfile constant 1;
            sizeDistribution { type RosinRammler; Q 3; min 2e-05; max 0.00015; d 8e-05; n 3; }
        }
        disc
        {
            type coneInjection; SOI 0; massFlowRate 2e-6; uniformParcelSize volume;
            injectionMethod disc; flowType flowRateAndDischarge; dInner 1e-4; dOuter 4e-4;
            duration 1000; position (0.1312 0.0231 0.0243); direction (1 -0.2 0.05);
            parcelsPerSecond 40.7; Cd constant 0.9; thetaInner constant 5; thetaOuter constant 15;
            flowRateProfile constant 1; sizeDistribution { type fixedValue; value 6e-05; }
        }
EOF
    elif [ "$1" = lookup ]; then
        cat <<'EOF'
        model1
        {
            type reactingLookupTableInjection; SOI 0.002; uniformParcelSize volume;
            inputFile "parcelInjectionProperties"; duration 1; parcelsPerSecond 600; randomise true;
        }
EOF
    elif [ "$1" = patch ]; then
        cat <<'EOF'
        model1
        {
            type patchInjection; SOI 0.002; massFlowRate 2e-6; uniformParcelSize volume;
            patchName inlet; duration 1; parcelsPerSecond 2500; U0 (1 0 0);
            sizeDistribution
            {
                type tabulatedDensity; Q 3;
                distribution ((20e-06 0.1) (40e-06 1) (60e-06 2) (80e-06 1.5) (100e-06 0.2));
            }
        }
EOF
    else
        cat <<'EOF'
        model1
        {
            type manualInjection; massTotal 1.570796e-09; uniformParcelSize volume; SOI 0;
            positionsFile "cloudPositions"; U0 (0 -0.5 0);
            sizeDistribution { type fixedValue; value 100e-06; }
        }
EOF
    fi
}

setUp() {  # dir T0 [kind: drops|patch]
    local c=$1 t0=$2 kind=${3:-drops} sch=explicit
    # Case semi: the spray case with semi-implicit cloud sources.
    if [ "$kind" = semi ]; then kind=spray; sch=semiImplicit; fi
    local steady=0 two=0
    local inj=
    if [ "$kind" = steady ]; then kind=patch; steady=1; fi
    if [ "$kind" = cone ]; then kind=patch; steady=1; inj=cone; fi
    if [ "$kind" = steadyState ]; then kind=patch; steady=2; fi
    if [ "$kind" = two ]; then kind=drops; two=1; fi
    local condense=0 local=0 rad=0 baffle=0
    if [ "$kind" = condense ]; then kind=drops; condense=1; fi
    if [ "$kind" = local ]; then kind=spray; local=1; fi
    if [ "$kind" = rad ]; then kind=drops; rad=1; fi
    if [ "$kind" = baffle ]; then kind=drops; baffle=1; fi
    local lookup=0
    if [ "$kind" = lookup ]; then kind=patch; lookup=1; fi
    local crit=0
    if [ "$kind" = critical ]; then kind=spray; crit=1; fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    if [ "$kind" = patch ] || [ "$kind" = mass ]; then
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ((0 0 0) (20 0 0) (20 5 0) (0 5 0) (0 0 5) (20 0 5) (20 5 5) (0 5 5));
blocks (hex (0 1 2 3 4 5 6 7) (8 4 3) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((3 7 6 2) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
);
EOF
    } > "$c/system/blockMeshDict"
    else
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
    fi
    { header dictionary controlDict
      cat <<EOF
solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-3;
writeControl timeStep; writeInterval 20;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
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
    "(Yi|H2O|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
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
species (air H2O);
defaultSpecie air;
air
{
    specie { molWeight 28.9596; }
    thermodynamics
    {
        Tlow 200; Thigh 3000; Tcommon 1000;
        highCpCoeffs (3.05809 0.00133634 -4.73394e-07 7.38653e-11 -3.34205e-15 -972.89 6.09034);
        lowCpCoeffs (3.393 0.000544363 -1.24622e-06 2.65579e-09 -1.35538e-12 -1029.28 4.43259);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
H2O
{
    specie { molWeight 18.0153; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (2.67215 0.00305629 -8.73026e-07 1.201e-10 -6.39162e-15 -29899.2 6.86282);
        lowCpCoeffs (3.38684 0.00347498 -6.3547e-06 6.96858e-09 -2.50659e-12 -30208.1 2.59023);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
liquids { H2O; }
solids {}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary fvModels
      cat <<'EOF'
buoyancyForce { type buoyancyForce; }
clouds { type clouds; libs ("liblagrangianParcel.so"); }
EOF
    } > "$c/constant/fvModels"
    { header vectorField cloudPositions
      echo '((0.05 0.005 0.005) (0.03 0.05 0.005) (0.07 0.08 0.005))'
    } > "$c/constant/cloudPositions"
    { header dictionary cloudProperties
      cat <<EOF
type $([ "$kind" = spray ] && echo sprayCloud || echo reactingCloud);
solution
{
    coupled true; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    sourceTerms { schemes { rho $sch 1; U $sch 1; Yi $sch 1; h $sch 1; radiation explicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; mu cell; T cell; Cp cell; kappa cell; p cell; }
    integrationSchemes { U Euler; T Euler; }
}
constantProperties { rho0 1000; T0 $t0; Cp0 4100; constantVolume false; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
$(injection "$([ "$lookup" = 1 ] && echo lookup || echo "${inj:-${kind/mass/patch}}")")
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    heatTransferModel RanzMarshall;
    compositionModel singlePhaseMixture;
    phaseChangeModel liquidEvaporation;
    stochasticCollisionModel none;
    surfaceFilmModel none;
    radiation off;
    standardWallInteractionCoeffs { type rebound; }
    RanzMarshallCoeffs { BirdCorrection off; }
$([ "$kind" = spray ] && echo '    atomisationModel none; breakupModel ReitzDiwakar;
    ReitzDiwakarCoeffs { solveOscillationEq yes; Cbag 6; Cb 0.785; Cstrip 0.5; Cs 10; }')
    singlePhaseMixtureCoeffs { phases (liquid { H2O 1; }); }
    liquidEvaporationCoeffs { enthalpyTransfer enthalpyDifference; activeLiquids (H2O); }
}
cloudFunctions {}
EOF
    } > "$c/constant/cloudProperties"
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 473 'type zeroGradient;'
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' '(0 0 0)' 'type noSlip;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 100000 'type fixedFluxPressure; value uniform 100000;'
    field "$c/0/H2O" volScalarField '[0 0 0 0 0 0 0]' 0.01 'type zeroGradient;'
    field "$c/0/air" volScalarField '[0 0 0 0 0 0 0]' 0.99 'type zeroGradient;'
    if [ "$kind" = mass ]; then
        { header dictionary fvModels
          cat <<'EOF'
buoyancyForce { type buoyancyForce; }
clouds { type clouds; libs ("liblagrangianParcel.so"); }
massIn
{
    type massSource;
    cellZone { type containsPoints; points ((0.0612 0.0201 0.0231)); }
    massFlowRate { type scale; scale squarePulse; start 0.004; duration 0.01; value 1e-5; }
}
massOut
{
    type massSource;
    cellZone { type box; min (0.151 -1 -1); max (1 1 1); }
    massFlowRate -5e-6;
}
EOF
        } > "$c/constant/fvModels"
        sources "$c/0/U" 'type uniformInletOutlet; uniformInletValue (0 0.5 0);' 'type uniformInletOutlet; uniformInletValue (0 0 0);'
        sources "$c/0/T" 'type uniformInletOutlet; uniformInletValue 400;' 'type internal;'
        sources "$c/0/H2O" 'type uniformInletOutlet; uniformInletValue 0.05;' 'type uniformFixedValue; uniformValue 0.01;'
        sources "$c/0/air" 'type uniformInletOutlet; uniformInletValue 0.95;' 'type uniformFixedValue; uniformValue 0.99;'
    fi
    [ "$steady" != 0 ] && steadyCase "$c"
    [ "$steady" = 2 ] && steadyStateCase "$c"
    [ "$two" = 1 ] && twoCase "$c"
    [ "$rad" = 1 ] && radCase "$c"
    [ "$lookup" = 1 ] && lookupCase "$c"
    [ "$condense" = 1 ] && condenseCase "$c"
    [ "$local" = 1 ] && localCase "$c"
    [ "$crit" = 1 ] && criticalCase "$c"
    [ "$baffle" = 1 ] && baffleCase "$c"
    return 0
}

localCase() {  # dir (after setUp spray): localInteraction naming the symmetry planes
    # (OpenFOAM 13/14: a constraint patch keeps its own reflection unless
    # the entry gives its patchType; front gives it, back does not).
    sed -i 's/patchInteractionModel standardWallInteraction;/patchInteractionModel localInteraction;/; s/standardWallInteractionCoeffs { type rebound; }/localInteractionCoeffs { patches ( walls { type rebound; e 0.7; mu 0.2; } back { type rebound; e 0.5; } front { type stick; patchType symmetryPlane; } ); }/' \
        "$1/constant/cloudProperties"
    # Aim the disc at back and the point injector at front.
    sed -i 's/position (0.0512 0.0731 0.0043); direction (0.1 -1 0.05);/position (0.0512 0.0731 0.0004); direction (0.1 -0.5 -1);/; s/position (0.0271 0.0623 0.0041); direction (0 -1 0);/position (0.0271 0.0623 0.0096); direction (0 -0.3 1);/' \
        "$1/constant/cloudProperties"
}

condenseCase() {  # dir: humid gas over cool drops with `condensation yes`
    # (OpenFOAM 13/14 lets the liquidEvaporation flux go negative; without
    # the switch it is clamped at 0 as in v1912/v2412).
    local c=$1
    sed -i 's/activeLiquids (H2O); }/activeLiquids (H2O); condensation yes; }/; s/T0 [0-9.]*;/T0 290;/' \
        "$c/constant/cloudProperties"
    sed -i 's/^internalField uniform 0.01;/internalField uniform 0.2;/' "$c/0/H2O"
    sed -i 's/^internalField uniform 0.99;/internalField uniform 0.8;/' "$c/0/air"
    sed -i 's/^internalField uniform 473;/internalField uniform 330;/' "$c/0/T"
}

criticalCase() {  # dir (after setUp spray): C7H16 parcels at its critical temperature
    # Case critical: the spray case with n-heptane parcels injected one ulp
    # below its critical temperature (540.2 K) into 800 K gas at 50 bar, no
    # phase change and the analytical temperature integration. There the
    # liquid's heat capacity is a^2/(t + rootVSmall) with t = 2.2e-16 (and t
    # = 0 once a parcel reaches TMax = Tc), so Beta dt of some parcels falls
    # between OpenFOAM 13's small (the machine epsilon) and v1912-v2606's
    # 1e-15: the exponential branch there (with 1e-15: dt) changes the gas
    # temperature by 1e-6.
    # The carrier gets a C7H16 specie (no initial mass; the JANAF data of
    # n-heptane) since the liquid's specie must be a carrier specie.
    python3 - "$1/constant/physicalProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("species (air H2O);", "species (air H2O C7H16);")
s = s.replace("liquids { H2O; }", """C7H16
{
    specie { molWeight 100.20557; }
    thermodynamics
    {
        Tlow 200; Thigh 6000; Tcommon 1000;
        highCpCoeffs (20.4565203 0.0348575357 -1.09226846e-05 1.67201776e-09 -9.8102485e-14 -32555.6365 -80.4405017);
        lowCpCoeffs (11.1532994 -0.00949419773 0.000195572075 -2.49753662e-07 9.84877715e-11 -26768.8904 -15.9096837);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
liquids { C7H16; }""")
open(p, "w").write(s)
PY
    field "$1/0/C7H16" volScalarField '[0 0 0 0 0 0 0]' 0 'type zeroGradient;'
    sed -i 's/phases (liquid { H2O 1; })/phases (liquid { C7H16 1; })/; s/phaseChangeModel liquidEvaporation;/phaseChangeModel none;/;
        /liquidEvaporationCoeffs/d; s/T0 350;/T0 540.19999999999993;/; s/integrationSchemes { U Euler; T Euler; }/integrationSchemes { U Euler; T analytical; }/' \
        "$1/constant/cloudProperties"
    # 50 bar (as in aachenBomb): below the vapour pressure, so the parcels'
    # TMax is the critical temperature, which they reach and keep.
    sed -i 's/^internalField uniform 473;/internalField uniform 800;/' "$1/0/T"
    sed -i 's/100000/5e+06/g' "$1/0/p"
}

baffleCase() {  # dir (after setUp drops): a cyclic baffle across the box at y = 0.04
    local c=$1
    { header dictionary createZonesDict
      cat <<'EOF'
below { type box; zoneType cell; box (-1 -1 -1) (1 0.04 1); }
baffle { type face; cellFaces outerInternal; below; }
EOF
    } > "$c/system/createZonesDict"
    { header dictionary createBafflesDict
      cat <<'EOF'
internalFacesOnly true;
baffles
{
    baffle
    {
        type faceZone; zoneName baffle;
        owner { name baffle0; type cyclic; neighbourPatch baffle1; }
        neighbour { name baffle1; type cyclic; neighbourPatch baffle0; }
    }
}
EOF
    } > "$c/system/createBafflesDict"
    # Two droplets start just above the baffle and fall through it (one
    # off the processor cut of bafflePar); the third rebounds off the floor.
    { header vectorField cloudPositions
      echo '((0.052 0.0415 0.005) (0.03 0.043 0.0075) (0.07 0.005 0.005))'
    } > "$c/constant/cloudPositions"
}

lookupCase() {  # dir (after setUp patch): lookup-table injection and the patch/face cloud functions
    local c=$1
    { header scalarListList parcelInjectionProperties
      cat <<'EOF'
(
    (0.185 0.012 0.02) (6.0 0.1 0) 6e-05 1000 2e-6 350 4100 (1)
    (0.18 0.025 0.025) (7.0 0 0.05) 8e-05 1000 3e-6 340 4100 (1)
    (0.175 0.038 0.03) (5.0 -0.1 0) 5e-05 1000 1e-6 360 4100 (1)
);
EOF
    } > "$c/constant/parcelInjectionProperties"
    { header dictionary createZonesDict
      echo 'outletZone { type patch; patch outlet; }'
    } > "$c/system/createZonesDict"
    python3 - "$c/constant/cloudProperties" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
s = s.replace("cloudFunctions {}", """cloudFunctions
{
    patchPostProcessing1 { type patchPostProcessing; maxStoredParcels 100; patches (outlet inlet); }
    facePostProcessing1 { type facePostProcessing; surfaceFormat vtk; resetOnWrite no; log yes; faceZones (outletZone); }
    particleTracks1 { type particleTracks; trackInterval 2; maxSamples 1000; resetOnWrite yes; }
}""")
open(p, "w").write(s)
PY
}

steadyCase() {  # dir: local time stepping, kEpsilon and a steady cloud
    local c=$1
    sed -i "s/endTime $END;/endTime $STEADY_END;/; s/deltaT 1e-3;/deltaT 1;/; s/writeInterval 20;/writeInterval $STEADY_END;/" \
        "$c/system/controlDict"
    sed -i 's/default Euler;/default localEuler;/; s/div(phi,Yi_h) Gauss upwind;/&\n    div(phi,k) Gauss upwind;\n    div(phi,epsilon) Gauss upwind;/' \
        "$c/system/fvSchemes"
    sed -i 's/"(Yi|H2O|h).\*"/"(Yi|H2O|h|k|epsilon).*"/; s/^PIMPLE .*/PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; maxCo 0.5; maxDeltaT 1e-3; rDeltaTSmoothingCoeff 0.5; alphaTemp 1; }/' \
        "$c/system/fvSolution"
    { header dictionary momentumTransport
      echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; printCoeffs off; }'
    } > "$c/constant/momentumTransport"
    sed -i 's/transient yes;/transient no; calcFrequency 2; maxTrackTime 0.01;/; s/sourceTerms { /&resetOnStartup false; /; s/dispersionModel none;/dispersionModel stochasticDispersionRAS;/' \
        "$c/constant/cloudProperties"
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 1e-3 'type fixedValue; value uniform 1e-4;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 1e-3 'type zeroGradient;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 0 'type calculated; value uniform 0;'
    sed -i 's/"(inlet|outlet)" { type zeroGradient; }/"(inlet|outlet)" { type calculated; value $internalField; }/' "$c/0/nut" "$c/0/alphat"
}

steadyStateCase() {  # dir (after steadyCase): steadyState time derivatives
    local c=$1
    sed -i 's/default localEuler;/default steadyState;/; s/div(phi,\(U\|K\|k\|epsilon\)) Gauss/div(phi,\1) bounded Gauss/' \
        "$c/system/fvSchemes"
    sed -i 's/^PIMPLE .*/PIMPLE { nCorrectors 1; nNonOrthogonalCorrectors 0; momentumPredictor yes; }\nrelaxationFactors { fields { p 0.3; rho 1; } equations { ".*" 0.7; } }/' \
        "$c/system/fvSolution"
    # An open outlet (a steady closed volume has no pressure level).
    sed -i 's/"(inlet|outlet)" { type zeroGradient; }/inlet { type zeroGradient; } outlet { type fixedValue; value $internalField; }/' "$c/0/p"
    grep -q 'outlet { type fixedValue' "$c/0/p" || { echo "steadyState: no outlet pressure"; exit 1; }
    # No dispersion: its eddy-lifetime tests flip on round-off (the steady
    # pressure level of 1e5 Pa leaves 1e-10 in U), which reorders the
    # random draws of every later parcel (the steady case covers it).
    sed -i 's/dispersionModel stochasticDispersionRAS;/dispersionModel none;/' "$c/constant/cloudProperties"
}

radCase() {  # dir (after setUp drops): the radiation fvModel, P1 with a grey gas
    local c=$1
    cat >> "$c/constant/fvModels" <<'EOF'
radiation { type radiation; libs ("libradiationModels.so"); }
EOF
    { header dictionary radiationProperties
      cat <<'EOF'
solverFreq 1;
radiationModel P1;
absorptionEmissionModel constant;
constantCoeffs { absorptivity 0.5; emissivity 0.5; E 0; }
scatterModel none;
sootModel none;
EOF
    } > "$c/constant/radiationProperties"
    field "$c/0/G" volScalarField '[1 0 -3 0 0 0 0]' 0 'type MarshakRadiation; emissivityMode lookup; emissivity uniform 1; value uniform 0;'
    sed -i 's/"(Yi|H2O|h).\*" {/"G.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }\n    &/' "$c/system/fvSolution"
}

twoCase() {  # dir: 2-D, kEpsilon with stochastic dispersion, a second (thermo) cloud
    local c=$1
    sed -i 's/(5 5 5)/(5 5 1)/; s/back { type symmetryPlane;/back { type empty;/; s/front { type symmetryPlane;/front { type empty;/' \
        "$c/system/blockMeshDict"
    sed -i 's/div(phi,Yi_h) Gauss upwind;/&\n    div(phi,k) Gauss upwind;\n    div(phi,epsilon) Gauss upwind;/' \
        "$c/system/fvSchemes"
    sed -i 's/"(Yi|H2O|h).\*"/"(Yi|H2O|h|k|epsilon).*"/' "$c/system/fvSolution"
    { header dictionary momentumTransport
      echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; printCoeffs off; }'
    } > "$c/constant/momentumTransport"
    sed -i 's/dispersionModel none;/dispersionModel stochasticDispersionRAS;/' "$c/constant/cloudProperties"
    sed -i 's/clouds { type clouds; libs ("liblagrangianParcel.so"); }/clouds { type clouds; libs ("liblagrangianParcel.so"); clouds (cloud dust); }/' \
        "$c/constant/fvModels"
    sed -i 's/^solids {}/solids { C { rho 2010; Cp 710; kappa 0.04; hf 0; emissivity 1; } CaCO3; }/' \
        "$c/constant/physicalProperties"
    { header vectorField dustPositions
      echo '((0.02 0.07 0.005) (0.05 0.05 0.005) (0.08 0.03 0.005))'
    } > "$c/constant/dustPositions"
    { header dictionary dustProperties
      cat <<'EOF2'
type thermoCloud;
solution
{
    coupled true; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    sourceTerms { schemes { U explicit 1; h explicit 1; radiation explicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; mu cell; T cell; Cp cell; kappa cell; p cell; }
    integrationSchemes { U Euler; T analytical; }
}
constantProperties { rho0 2500; T0 300; Cp0 900; epsilon0 1; f0 0.5; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type manualInjection; massTotal 2e-9; uniformParcelSize volume; SOI 0;
            positionsFile "dustPositions"; U0 (0 0 0);
            sizeDistribution { type fixedValue; value 50e-06; }
        }
    }
    dispersionModel stochasticDispersionRAS;
    patchInteractionModel standardWallInteraction;
    heatTransferModel RanzMarshall;
    stochasticCollisionModel none;
    surfaceFilmModel none;
    radiation off;
    compositionModel singlePhaseMixture;
    standardWallInteractionCoeffs { type rebound; }
    RanzMarshallCoeffs { BirdCorrection false; }
    singlePhaseMixtureCoeffs { phases (solid { CaCO3 1; }); }
}
cloudFunctions {}
EOF2
    } > "$c/constant/dustProperties"
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 1e-3 'type fixedValue; value uniform 1e-4;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 1e-3 'type zeroGradient;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 0 'type calculated; value uniform 0;'
    sed -i 's/"(back|front)" { type symmetryPlane; }/"(back|front)" { type empty; }/' "$c"/0/*
}

sources() {  # file massIn-condition massOut-condition
    printf 'sources\n{\n    massIn { %s }\n    massOut { %s }\n}\n' "$2" "$3" >> "$1"
}

GAS="T U p H2O rho"
# name:base-case:processors:simple n
PAR_CASES=${VELA_FCLOUD_PAR_CASES:-patchPar:patch:2:1_2_1 sprayPar:spray:4:2_2_1 bafflePar:baffle:2:2_1_1 baffleCut:baffle:5:1_5_1}
# name:base-case: OpenFOAM 13 runs the case to $HALF and stores that output
# (fields and parcels as OpenFOAM 13 writes them); OpenFOAM 13 and VelaCFD
# both restart from it and run to $END.
RESTART_CASES=${VELA_FCLOUD_RESTART_CASES:-sprayRestart:spray}
HALF=0.01
# Restart-only parcel fields: OpenFOAM 13/14's SprayParcel writes the
# injection model's index (no user field).
RESTART_FIELDS="injector,d0"
setHalf() {  # dir: stop at $HALF
    sed -i "s/endTime $END;/endTime $HALF;/; s/writeInterval 20;/writeInterval 10;/" "$1/system/controlDict"
}
setRestart() {  # dir: continue from the latest time to $END
    sed -i "s/endTime $HALF;/endTime $END;/; s/startFrom startTime;/startFrom latestTime;/; s/writeInterval 20;/writeInterval 10;/" "$1/system/controlDict"
}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

decompDict() {  # dir processors n
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "$2" "${3//_/ }"
    } > "$1/system/decomposeParDict"
}
# VELA_FCLOUD_CASES picks cases (MAKE_REFERENCE then rewrites only those).
CASES=${VELA_FCLOUD_CASES:-drops patch mass spray semi steady steadyState cone two lookup condense local rad critical baffle}
# The steady (local time stepping) cases: no parcels to compare.
steadyKind() { [ "$1" = steady ] || [ "$1" = steadyState ] || [ "$1" = cone ]; }
CONE_PAR=${VELA_FCLOUD_CONE_PAR:-1}
# Case conePar: 2 processors, one injector on each, restarted halfway.
coneParHalves() {  # dir command...: runs to STEADY_END/2, then on to STEADY_END
    local c=$1 cd_=$1/system/controlDict; shift
    sed -i "s/endTime $STEADY_END;/endTime $((STEADY_END / 2));/; s/writeInterval $STEADY_END;/writeInterval $((STEADY_END / 2));/" "$cd_"
    (cd "$c" && "$@" > log.first 2>&1 < /dev/null) || return 1
    printf 'startFrom latestTime;\nendTime %s;\n' "$STEADY_END" >> "$cd_"
    (cd "$c" && "$@" > log.second 2>&1 < /dev/null)
}
CLOUD_FIELDS="U,d,T,Cp,nParticle,age"
cloudFields() {  # reference-cloud vela-cloud: CLOUD_FIELDS at CLOUD_TOL, Cp at CP_TOL
    python3 "$CLOUD" "$1" "$2" "$CLOUD_TOL" "${CLOUD_FIELDS/,Cp/}" && python3 "$CLOUD" "$1" "$2" "$CP_TOL" Cp
}
# The particleTracks files (sample order is OpenFOAM's: compared in order).
TRACK_FILES="positions U d T YH2O(l) origId origProcId"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"
        mkdir -p "$REF/$k/lagrangian/cloud"
        setUp "$WORK/$k" 350 "$k"
        (cd "$WORK/$k" && blockMesh > log.blockMesh 2>&1 &&
            { [ ! -f system/createZonesDict ] || createZones > log.createZones 2>&1; } &&
            { [ ! -f system/createBafflesDict ] || createBaffles -overwrite > log.createBaffles 2>&1; } &&
            foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $k"; exit 1; }
        if steadyKind "$k"; then
            rmdir "$REF/$k/lagrangian/cloud" "$REF/$k/lagrangian"
            for f in $GAS k epsilon; do gzip -9 -c "$WORK/$k/$STEADY_END/$f" > "$REF/$k/$f.gz"; done
            continue
        fi
        for f in $GAS; do gzip -9 -c "$WORK/$k/$END/$f" > "$REF/$k/$f.gz"; done
        for f in positions $(echo "$CLOUD_FIELDS" | tr , ' ') origId; do
            gzip -9 -c "$WORK/$k/$END/lagrangian/cloud/$f" > "$REF/$k/lagrangian/cloud/$f.gz"
        done
        if [ -d "$WORK/$k/$END/lagrangian/cloudTracks" ]; then
            mkdir -p "$REF/$k/lagrangian/cloudTracks"
            for f in $TRACK_FILES; do
                gzip -9 -c "$WORK/$k/$END/lagrangian/cloudTracks/$f" > "$REF/$k/lagrangian/cloudTracks/$f.gz"
            done
        fi
        if [ -d "$WORK/$k/postProcessing" ]; then
            (cd "$WORK/$k" && tar -cf - --sort=name --owner=0 --group=0 --mtime=@0 postProcessing) | gzip -9 -n > "$REF/$k/postProcessing.tar.gz"
        fi
        if [ "$k" = two ]; then
            mkdir -p "$REF/$k/lagrangian/dust"
            for f in positions $(echo "$CLOUD_FIELDS" | tr , ' ') origId; do
                gzip -9 -c "$WORK/$k/$END/lagrangian/dust/$f" > "$REF/$k/lagrangian/dust/$f.gz"
            done
            for f in k epsilon; do gzip -9 -c "$WORK/$k/$END/$f" > "$REF/$k/$f.gz"; done
        fi
    done
    if [ "$CONE_PAR" = 1 ]; then
        c=$WORK/conePar
        setUp "$c" 350 cone
        decompDict "$c" 2 2_1_1
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1) &&
            coneParHalves "$c" $MPIRUN -np 2 foamRun -parallel &&
            (cd "$c" && reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed for conePar"; exit 1; }
        mkdir -p "$REF/conePar"
        for f in $GAS k epsilon; do gzip -9 -n -c "$c/$STEADY_END/$f" > "$REF/conePar/$f.gz"; done
    fi
    for e in $PAR_CASES; do
        IFS=: read -r k base np n <<< "$e"
        rm -rf "${REF:?}/$k"
        setUp "$WORK/$k" 350 "$base"
        decompDict "$WORK/$k" "$np" "$n"
        (cd "$WORK/$k" && blockMesh > log.blockMesh 2>&1 &&
            { [ ! -f system/createZonesDict ] || createZones > log.createZones 2>&1; } &&
            { [ ! -f system/createBafflesDict ] || createBaffles -overwrite > log.createBaffles 2>&1; } &&
            decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np "$np" foamRun -parallel > log.foamRun 2>&1 < /dev/null &&
            reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed for $k"; exit 1; }
        mkdir -p "$REF/$k"
        for f in $GAS; do gzip -9 -c "$WORK/$k/$END/$f" > "$REF/$k/$f.gz"; done
        for pd in "$WORK/$k"/processor*; do
            c=$pd/$END/lagrangian/cloud
            [ -f "$c/origId" ] || continue
            mkdir -p "$REF/$k/$(basename "$pd")"
            for f in positions $(echo "$CLOUD_FIELDS" | tr , ' ') origId origProcId; do
                gzip -9 -c "$c/$f" > "$REF/$k/$(basename "$pd")/$f.gz"
            done
        done
    done
    for e in $RESTART_CASES; do
        IFS=: read -r k base <<< "$e"
        rm -rf "${REF:?}/$k"
        setUp "$WORK/$k" 350 "$base"
        setHalf "$WORK/$k"
        (cd "$WORK/$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun.half 2>&1) ||
            { echo "OpenFOAM failed for $k (first half)"; exit 1; }
        mkdir -p "$REF/$k/lagrangian/cloud"
        (cd "$WORK/$k" && tar -cf - --sort=name --owner=0 --group=0 --mtime=@0 "$HALF") | gzip -9 -n > "$REF/$k/half.tar.gz"
        setRestart "$WORK/$k"
        (cd "$WORK/$k" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for $k (restart)"; exit 1; }
        for f in $GAS; do gzip -9 -c "$WORK/$k/$END/$f" > "$REF/$k/$f.gz"; done
        for f in positions $(echo "$CLOUD_FIELDS,$RESTART_FIELDS" | tr , ' ') origId; do
            gzip -9 -c "$WORK/$k/$END/lagrangian/cloud/$f" > "$REF/$k/lagrangian/cloud/$f.gz"
        done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

reference() {  # case -> unpacked reference time directory
    local r=$WORK/reference/$1/$END
    rm -rf "${WORK:?}/reference/$1"; mkdir -p "$r/lagrangian/cloud"
    for f in "$REF/$1"/*.gz; do
        case $f in *.tar.gz) continue ;; esac
        gunzip -c "$f" > "$r/$(basename "$f" .gz)"
    done
    for cl in cloud dust; do
        [ -d "$REF/$1/lagrangian/$cl" ] || continue
        mkdir -p "$r/lagrangian/$cl"
        for f in "$REF/$1"/lagrangian/$cl/*.gz; do gunzip -c "$f" > "$r/lagrangian/$cl/$(basename "$f" .gz)"; done
    done
    echo "$r"
}

compare() {  # reference-case vela-time-dir
    local ref ok=0 tol=$TOL utol=$U_TOL
    ref=$(reference "$1")
    # steadyState: the 1e-10 of U that the 1e5 Pa pressure level leaves
    # (solver round-off) grows through the parcels' evaporation (some reach
    # TMin) to ~1e-7 in 8 iterations.
    if [ "$1" = steadyState ]; then tol=$SS_TOL; utol=$SS_U_TOL; fi
    python3 "$FIELDS" "$2" "$ref" "$tol" T p H2O rho || ok=1
    python3 "$FIELDS" "$2" "$ref" "$utol" U || ok=1
    if steadyKind "${1%Par}"; then
        python3 "$FIELDS" "$2" "$ref" "$tol" k epsilon || ok=1
    else
        cloudFields "$ref/lagrangian/cloud" "$2/lagrangian/cloud" || ok=1
    fi
    if [ -f "$REF/$1/postProcessing.tar.gz" ]; then
        # The cloud functions' files (patchPostProcessing records and the
        # header OpenFOAM 13 writes without hits, the legacy VTK surface
        # and .dat of facePostProcessing): the same text, numbers equal to
        # the cloud tolerance (relative to each file's largest magnitude).
        local pp=$WORK/reference/$1/pp
        rm -rf "${pp:?}"; mkdir -p "$pp"
        tar -xzf "$REF/$1/postProcessing.tar.gz" -C "$pp"
        local f
        for f in $(cd "$pp" && find postProcessing -type f | sort); do
            if python3 - "$pp/$f" "$2/../$f" "$CLOUD_TOL" <<'PY'
import re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
try:
    a, b = open(sys.argv[1]).read(), open(sys.argv[2]).read()
except OSError:
    sys.exit(1)
if num.sub("#", a) != num.sub("#", b):
    sys.exit(1)
x = [float(v) for v in num.findall(a)]
y = [float(v) for v in num.findall(b)]
m = max([abs(v) for v in x] + [1e-300])
d = max([abs(p - q) for p, q in zip(x, y)] + [0])
print("  max |diff| / max |value| = %.3g" % (d / m), end="")
sys.exit(0 if d <= float(sys.argv[3]) * m else 1)
PY
            then echo "  $f matches OpenFOAM 13"
            else echo "  $f differs from OpenFOAM 13"; ok=1; fi
        done
    fi
    if [ -d "$REF/$1/lagrangian/cloudTracks" ]; then
        # The tracks cloud: same files (no mass0 in OpenFOAM 13's reacting
        # parcel), same sample count and order, values to the cloud tolerance.
        local t
        for t in $TRACK_FILES mass0; do
            if [ "$t" = mass0 ]; then
                [ -f "$2/lagrangian/cloudTracks/mass0" ] && { echo "  cloudTracks/mass0 written (OpenFOAM 13 has none)"; ok=1; }
                continue
            fi
            if python3 - "$REF/$1/lagrangian/cloudTracks/$t.gz" "$2/lagrangian/cloudTracks/$t" "$CLOUD_TOL" <<'PY'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def body(p, z):
    s = (gzip.open(p, "rt") if z else open(p)).read()
    return s[s.index("}", s.index("FoamFile")) + 1:]
try:
    a, b = body(sys.argv[1], True), body(sys.argv[2], False)
except OSError:
    sys.exit(1)
x = [float(v) for v in num.findall(a)]
y = [float(v) for v in num.findall(b)]
if len(x) != len(y):
    print("  %d numbers, OpenFOAM 13 %d" % (len(y), len(x)), end="")
    sys.exit(1)
m = max([abs(v) for v in x] + [1e-300])
d = max([abs(p - q) for p, q in zip(x, y)] + [0])
print("  max |diff| / max |value| = %.3g" % (d / m), end="")
sys.exit(0 if d <= float(sys.argv[3]) * m else 1)
PY
            then echo "  cloudTracks/$t matches OpenFOAM 13"
            else echo "  cloudTracks/$t differs from OpenFOAM 13"; ok=1; fi
        done
    fi
    if [ "$1" = two ]; then
        python3 "$FIELDS" "$2" "$ref" "$TOL" k epsilon || ok=1
        echo "-- dust"
        cloudFields "$ref/lagrangian/dust" "$2/lagrangian/dust" || ok=1
    fi
    return $ok
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/createZonesDict ] || "$BUILD/vela" createZones > log.createZones 2>&1; } &&
        { [ ! -f system/createBafflesDict ] || "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1; } &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for k in $CASES; do
    setUp "$WORK/$k" 350 "$k"
    runVela "$WORK/$k"
    t=$END; steadyKind "$k" && t=$STEADY_END
    if compare "$k" "$WORK/$k/$t" > "$WORK/$k/compare.log" 2>&1; then
        cat "$WORK/$k/compare.log"; echo "PASS $k"
    else
        cat "$WORK/$k/compare.log"; echo "FAIL $k"; fail=1
    fi
done

if [ "$CONE_PAR" = 1 ]; then
    c=$WORK/conePar
    setUp "$c" 350 cone
    decompDict "$c" 2 2_1_1
    { (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) &&
        coneParHalves "$c" $MPIRUN -np 2 "$BUILD/vela" -parallel -strict -case "$c" &&
        (cd "$c" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1); } ||
        { echo "vela failed for conePar"; tail -20 "$c"/log.first "$c"/log.second; exit 1; }
    if compare conePar "$c/$STEADY_END"; then echo "PASS conePar"; else echo "FAIL conePar"; fail=1; fi
fi

for e in $PAR_CASES; do
    IFS=: read -r k base np n <<< "$e"
    setUp "$WORK/$k" 350 "$base"
    decompDict "$WORK/$k" "$np" "$n"
    (cd "$WORK/$k" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/createZonesDict ] || "$BUILD/vela" createZones > log.createZones 2>&1; } &&
        { [ ! -f system/createBafflesDict ] || "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1; } &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np "$np" "$BUILD/vela" -parallel -strict -case "$WORK/$k" > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "vela failed for $k"; tail -20 "$WORK/$k/log.vela"; exit 1; }
    ok=0
    {
        ref=$WORK/reference/$k/$END
        rm -rf "${WORK:?}/reference/$k"; mkdir -p "$ref"
        for f in "$REF/$k"/*.gz; do gunzip -c "$f" > "$ref/$(basename "$f" .gz)"; done
        python3 "$FIELDS" "$WORK/$k/$END" "$ref" "$TOL" T p H2O rho || ok=1
        python3 "$FIELDS" "$WORK/$k/$END" "$ref" "$U_TOL" U || ok=1
        for pd in "$WORK/$k"/processor*; do
            pn=$(basename "$pd")
            if [ ! -d "$REF/$k/$pn" ]; then
                [ -f "$pd/$END/lagrangian/cloud/origId" ] && { echo "$pn: parcels where OpenFOAM has none"; ok=1; }
                continue
            fi
            mkdir -p "$ref/$pn"
            for f in "$REF/$k/$pn"/*.gz; do gunzip -c "$f" > "$ref/$pn/$(basename "$f" .gz)"; done
            echo "-- $pn"
            cloudFields "$ref/$pn" "$pd/$END/lagrangian/cloud" || ok=1
        done
    } > "$WORK/$k/compare.log" 2>&1
    cat "$WORK/$k/compare.log"
    if [ "$ok" = 0 ]; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

for e in $RESTART_CASES; do
    IFS=: read -r k base <<< "$e"
    setUp "$WORK/$k" 350 "$base"
    (cd "$WORK/$k" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && tar -xzf "$REF/$k/half.tar.gz") ||
        { echo "set-up failed for $k"; exit 1; }
    setRestart "$WORK/$k"
    (cd "$WORK/$k" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $k"; tail -20 "$WORK/$k/log.vela"; exit 1; }
    ok=0
    {
        compare "$k" "$WORK/$k/$END" || ok=1
        ref=$WORK/reference/$k/$END
        python3 "$CLOUD" "$ref/lagrangian/cloud" "$WORK/$k/$END/lagrangian/cloud" "$CLOUD_TOL" "$RESTART_FIELDS" || ok=1
        [ ! -e "$WORK/$k/$END/lagrangian/cloud/user" ] || { echo "user: a parcel field OpenFOAM 13 does not write"; ok=1; }
    } > "$WORK/$k/compare.log" 2>&1
    cat "$WORK/$k/compare.log"
    if [ "$ok" = 0 ]; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

setUp "$WORK/control" 350.1
runVela "$WORK/control"
if compare drops "$WORK/control/$END" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the droplets' injection temperature"; fail=1
else
    echo "PASS must-fail control (T0 350 -> 350.1)"
fi

[ "$fail" = 0 ] && echo "== foundation clouds validation: PASS" || { echo "== foundation clouds validation: FAIL"; exit 1; }
