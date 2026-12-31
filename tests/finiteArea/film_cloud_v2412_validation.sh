#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's cloud-film coupling on finite-area
# films: kinematicParcelFoam with a kinematicCloud whose surfaceFilmModel is
# kinematicSurfaceFilm, onto a velocityFilmShell wall (kinematicThinFilm).
# OpenFOAM v1912, which CI installs, has neither, so the results are compared
# with what OpenFOAM v2412 computed for the same cases, stored in
# tests/finiteArea/data/filmCloudV2412/<case> (17 digits).
#
# Both cases: an L-shaped channel of three 12^3 blocks, the film on the three
# walls of the inner corner (two bends), air coming in at the top, a film
# inflow at its top edge, two coneInjections spraying RosinRammler droplets at
# the film, film separation (OwenRyley) at the bends, and a limitHeight
# faOption. Tight solver tolerances.
#   absorb  parcels hitting the film are absorbed (mass and momentum sources
#           into the film), limitHeight max 2.5e-4 (active from ~0.1 s)
#   bounce  parcels bounce off the film; separated film parcels start
#           injectionOffset 1.5 x max(d, h) off the wall, those under
#           minDiameter 2.4e-4 are dropped
#   reacting  reactingParcelFoam (as the liquidFilmStepWithSprinklers
#           tutorial): a reacting cloud whose thermoSurfaceFilm absorbs
#           into the film (injectionOffset 5, minDiameter 1e-4), air as a
#           const/hConst reactingMixture, and setTimeStepFaRegion keeping
#           the film Courant number below regionFaMaxCo 0.02
#   splash  reacting, with the film over two patches (v2412 builds a film
#           per velocityFilmShell patch; the cloud and the written fields
#           see the first) and splashBai interaction (8 m/s sprays: dry and
#           wet splashing, wet bounce and spread)
# reacting also runs on 4 processors against OpenFOAM v2412's 4-processor
# run (see below).
# 0.3 s; U, p, the film fields and the parcels (matched by origId) must
# agree within 1e-8 of their largest reference value (they agree to ~1e-13).
# This also covers v2412 coneInjection's injector order (shuffled with the
# cloud's random numbers before each parcel).
# Must-fail controls: absorb with limitHeight max 2.6e-4, bounce with
# injectionOffset 1.6, reacting with regionFaMaxCo 0.021 and splash with
# Cf 0.61 must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/finiteArea/film_cloud_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "film_cloud_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_cloud_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/filmCloudV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/../lagrangian/compare_cloud.py"
TOL=${VELA_FILM_TOL:-1e-8}
END=0.3
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir variant
makeCase() {
    local c=$1 v=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0/finite-area" "$c/constant" "$c/system/finite-area"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (1 0 0) (2 0 0) (2 1 0) (2 2 0) (1 2 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (2 0 1) (2 1 1) (2 2 1) (1 2 1) (1 1 1) (0 1 1)
);
blocks
(
    hex (0 1 6 7 8 9 14 15) (12 12 12) simpleGrading (1 1 1)
    hex (1 2 3 6 9 10 11 14) (12 12 12) simpleGrading (1 1 1)
    hex (6 3 4 5 14 11 12 13) (12 12 12) simpleGrading (1 1 1)
);
edges ();
boundary
(
    filmWalls { type wall; faces ((0 8 15 7) (6 14 15 7) (6 14 13 5)); }
    top { type patch; faces ((4 12 13 5)); }
    bottom { type patch; faces ((1 9 8 0) (2 10 9 1)); }
    sides { type wall; faces ((2 3 11 10) (3 4 12 11)); }
);
defaultPatch { type wall; name frontAndBack; }
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application kinematicParcelFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.005;
writeControl adjustable; writeInterval 0.1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6;
adjustTimeStep yes; maxCo 0.9; regionFaMaxCo 1; maxDeltaT 0.1;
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
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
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
    "(p|pFinal)" { solver PBiCGStab; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 3000; }
    "(U|UFinal)" { solver smoothSolver; smoother GaussSeidel; tolerance 1e-15; relTol 0; maxIter 3000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary faMeshDefinition
      cat <<'EOF'
polyMeshPatches (filmWalls);
boundary
{
    top { type patch; ownerPolyPatch filmWalls; neighbourPolyPatch top; }
    bottom { type patch; ownerPolyPatch filmWalls; neighbourPolyPatch bottom; }
    frontAndBack { type patch; ownerPolyPatch filmWalls; neighbourPolyPatch frontAndBack; }
}
EOF
    } > "$c/system/finite-area/faMeshDefinition"
    { header dictionary faSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phif_film,hf_film) Gauss upwind;
    div(phi2s_film,Uf_film) Gauss upwind;
    div(faceAreaNormals) Gauss linear;
}
laplacianSchemes { default none; laplacian(hf_film) Gauss linear corrected; }
interpolationSchemes { default linear; }
lnGradSchemes { default corrected; }
fluxRequired { hf_film true; }
EOF
    } > "$c/system/finite-area/faSchemes"
    { header dictionary faSolution
      cat <<'EOF'
solvers
{
    "(Uf_film|hf_film)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 3000; }
}
PIMPLE { momentumPredictor true; nOuterCorr 1; nCorr 1; nFilmCorr 1; }
relaxationFactors { hf_film 1; Uf_film 1; }
EOF
    } > "$c/system/finite-area/faSolution"
    local hmax=0.00025 h0=0.0001
    [ "$v" = bounce ] && { hmax=0.005; h0=0.0005; }
    { header dictionary faOptions
      echo "limitHeight1 { active yes; type limitHeight; region velocityFilmShell; h hf_film; selectionMode all; max $hmax; }"
    } > "$c/system/faOptions"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.8 0);'; } > "$c/constant/g"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05; rhoInf 1.2;'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    local film="interactionType absorb;"
    [ "$v" = bounce ] && film="interactionType bounce; injectionOffset 1.5; minDiameter 0.00024;"
    { header dictionary kinematicCloudProperties
      cat <<EOF
solution
{
    active true; coupled yes; transient yes; cellValueSourceCorrection no; maxCo 0.3;
    sourceTerms { schemes { U semiImplicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; muc cell; p cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type coneInjection;
            SOI 0;
            duration 0.4;
            positionAxis
            (
                ((1.15 1.6 0.3) (-1 -0.2 0))
                ((1.15 1.3 0.6) (-1 0.1 0.1))
            );
            massTotal 0.02;
            parcelsPerInjector 400;
            parcelBasisType mass;
            flowRateProfile constant 1;
            Umag constant 2.0;
            thetaInner constant 0;
            thetaOuter constant 20;
            sizeDistribution
            {
                type RosinRammler;
                RosinRammlerDistribution { minValue 5e-04; maxValue 0.0012; lambda 7.5e-04; n 3; }
            }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    stochasticCollisionModel none;
    surfaceFilmModel kinematicSurfaceFilm;
    standardWallInteractionCoeffs { type rebound; }
    kinematicSurfaceFilmCoeffs { $film }
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    { header volScalarField T
      echo 'dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField { ".*" { type fixedValue; value uniform 300; } }'
    } > "$c/0/T"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    top { type zeroGradient; }
    bottom { type totalPressure; p0 uniform 0; }
    "(filmWalls|sides|frontAndBack)" { type zeroGradient; }
}
EOF
    } > "$c/0/p"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    top { type fixedValue; value uniform (0 -0.1 0); }
    bottom { type inletOutlet; value uniform (0 0 0); inletValue uniform (0 0 0); }
    "(sides|frontAndBack)" { type noSlip; }
    filmWalls
    {
        type velocityFilmShell;
        value uniform (0 0 0);
        active true;
        U U;
        pRef 1e5;
        T0 300;
        thermo { H2O; }
        turbulence laminar;
        laminarCoeffs { shearStress simple; friction ManningStrickler; n 0.005; Cf 0; }
        injectionModels (filmSeparation);
        forces ();
        filmSeparationCoeffs { model OwenRyley; definedPatchRadii 0; minInvR1 0; deltaByR1Min 0; }
        region film;
        liquidFilmModel kinematicThinFilm;
    }
}
EOF
    } > "$c/0/U"
    { header areaScalarField hf_film
      cat <<EOF
dimensions [0 1 0 0 0 0 0];
internalField uniform $h0;
boundaryField
{
    top { type fixedValue; value uniform 0.002; }
    "(bottom|frontAndBack)" { type zeroGradient; }
}
EOF
    } > "$c/0/finite-area/hf_film"
    { header areaVectorField Uf_film
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    top { type fixedValue; value uniform (0 -0.1 0); }
    bottom { type inletOutlet; phi phif_film; value uniform (0 0 0); inletValue uniform (0 0 0); }
    frontAndBack { type zeroGradient; }
}
EOF
    } > "$c/0/finite-area/Uf_film"
}

# toReacting dir: the case as reactingParcelFoam (laminar, air as a
# const/hConst reactingMixture, a reacting cloud with thermoSurfaceFilm).
toReacting() {
    local c=$1
    sed -i 's/^application kinematicParcelFoam;/application reactingParcelFoam;/; s/regionFaMaxCo 1;/regionFaMaxCo 0.02;/' \
        "$c/system/controlDict"
    echo 'functions { faRegionCo { type setTimeStepFaRegion; } }' >> "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(phi,h) Gauss upwind;
    div(phi,Yi_h) Gauss upwind;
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
    "rho.*" { solver PCG; preconditioner DIC; tolerance 0; relTol 0; }
    "(p_rgh|p_rghFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 3000; }
    "(U|h|Yi|air)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 3000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    rm -f "${c:?}/constant/transportProperties"
    { header dictionary thermophysicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture reactingMixture; transport const; thermo hConst;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
chemistryReader foamChemistryReader;
foamChemistryFile "<constant>/foam.inp";
foamChemistryThermoFile "<constant>/foam.dat";
inertSpecie air;
liquids { H2O; }
solids {}
EOF
    } > "$c/constant/thermophysicalProperties"
    { header dictionary foam.inp; echo 'species ( air ); reactions {}'; } > "$c/constant/foam.inp"
    { header dictionary foam.dat
      echo 'air { specie { molWeight 28.9; } thermodynamics { Cp 1005; Hf 0; } transport { mu 1.82e-05; Pr 0.71; } }'
    } > "$c/constant/foam.dat"
    { header volScalarField T
      echo 'dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField { ".*" { type fixedValue; value uniform 300; } }'
    } > "$c/0/T"
    { header volScalarField Ydefault
      echo 'dimensions [0 0 0 0 0 0 0]; internalField uniform 1;'
      echo 'boundaryField { top { type fixedValue; value uniform 1; } bottom { type inletOutlet; inletValue uniform 1; value uniform 1; } ".*" { type zeroGradient; } }'
    } > "$c/0/Ydefault"
    { header volScalarField p
      echo 'dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField { ".*" { type calculated; value uniform 1e5; } }'
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo 'dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;'
      echo 'boundaryField { bottom { type totalPressure; p0 uniform 1e5; } ".*" { type fixedFluxPressure; } }'
    } > "$c/0/p_rgh"
    sed -e 's/^    active true; coupled yes;/    active true; coupled no;/' \
        -e 's/^    sourceTerms .*/    sourceTerms { schemes { rho explicit 1; U explicit 1; Yi explicit 1; h explicit 1; radiation explicit 1; } }/' \
        -e 's/^    interpolationSchemes .*/    interpolationSchemes { rho cell; U cellPoint; thermo:mu cell; T cell; Cp cell; kappa cell; p cell; }/' \
        -e 's/^    integrationSchemes .*/    integrationSchemes { U Euler; T analytical; }/' \
        -e 's/^constantProperties .*/constantProperties { rho0 1000; T0 300; Cp0 4187; constantVolume true; }/' \
        -e 's/^    surfaceFilmModel kinematicSurfaceFilm;/    surfaceFilmModel thermoSurfaceFilm; radiation off; heatTransferModel none; compositionModel singleMixtureFraction; phaseChangeModel none; devolatilisationModel none; surfaceReactionModel none;\n    singleMixtureFractionCoeffs { phases ( gas {} liquid { H2O 1; } solid {} ); YGasTot0 0; YLiquidTot0 1; YSolidTot0 0; }/' \
        -e 's/^    kinematicSurfaceFilmCoeffs .*/    thermoSurfaceFilmCoeffs { interactionType absorb; injectionOffset 5; minDiameter 1e-4; }/' \
        "$c/constant/kinematicCloudProperties" > "$c/constant/reactingCloud1Properties"
    rm -f "${c:?}/constant/kinematicCloudProperties"
}

# toSplash dir: the reacting case with the film walls split into filmWalls
# and filmWalls2 and splashBai parcels.
toSplash() {
    local c=$1
    toReacting "$c"
    sed -i 's/^    filmWalls { type wall; faces ((0 8 15 7) (6 14 15 7) (6 14 13 5)); }/    filmWalls { type wall; faces ((0 8 15 7) (6 14 15 7)); }\n    filmWalls2 { type wall; faces ((6 14 13 5)); }/' \
        "$c/system/blockMeshDict"
    { header dictionary faMeshDefinition
      cat <<'EOF'
polyMeshPatches (filmWalls filmWalls2);
boundary
{
    top { type patch; ownerPolyPatch filmWalls2; neighbourPolyPatch top; }
    bottom { type patch; ownerPolyPatch filmWalls; neighbourPolyPatch bottom; }
    frontAndBack1 { type patch; ownerPolyPatch filmWalls; neighbourPolyPatch frontAndBack; }
    frontAndBack2 { type patch; ownerPolyPatch filmWalls2; neighbourPolyPatch frontAndBack; }
}
EOF
    } > "$c/system/finite-area/faMeshDefinition"
    sed -i 's/^    filmWalls$/    "filmWalls.*"/; s/"(filmWalls|sides|frontAndBack)"/"(filmWalls.*|sides|frontAndBack)"/' "$c/0/U" "$c/0/p_rgh"
    sed -i 's/"(bottom|frontAndBack)"/"(bottom|frontAndBack.*)"/; s/^    frontAndBack { type zeroGradient; }/    "frontAndBack.*" { type zeroGradient; }/' \
        "$c/0/finite-area/hf_film" "$c/0/finite-area/Uf_film"
    sed -i 's/Umag constant 2.0;/Umag constant 8.0;/; s/^    thermoSurfaceFilmCoeffs .*/    thermoSurfaceFilmCoeffs { interactionType splashBai; deltaWet 0.0002; Adry 2630; Awet 1320; Cf 0.6; }/' \
        "$c/constant/reactingCloud1Properties"
}

# The case's cloud and application.
cloudOf() { case $1 in reacting | splash) echo reactingCloud1 ;; *) echo kinematicCloud ;; esac; }
appOf() { case $1 in reacting | splash) echo reactingParcelFoam ;; *) echo kinematicParcelFoam ;; esac; }
# makeVariant dir name: the case of a variant.
makeVariant() {
    makeCase "$1" "$2"
    case $2 in
    reacting) toReacting "$1" ;;
    splash) toSplash "$1" ;;
    esac
}

GAS_FIELDS="U p"
FILM_FIELDS="hf_film Uf_film pf_film phif_film phi2s_film"
CLOUD_FILES="positions origId U d"
CASES="absorb bounce reacting splash"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for name in $CASES; do
        of=$WORK/${name}_of
        makeVariant "$of" "$name"
        (cd "$of" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
            $(appOf "$name") > log.run 2>&1) || { echo "$name: OpenFOAM v2412 failed (see $of)"; exit 1; }
        rm -rf "${REF:?}/${name:?}"
        mkdir -p "$REF/$name/finite-area" "$REF/$name/lagrangian/$(cloudOf "$name")"
        for f in $GAS_FIELDS; do cp "$of/$END/$f" "$REF/$name/"; done
        for f in $FILM_FIELDS; do cp "$of/$END/finite-area/$f" "$REF/$name/finite-area/"; done
        for f in $CLOUD_FILES; do
            cp "$of/$END/lagrangian/$(cloudOf "$name")/$f" "$REF/$name/lagrangian/$(cloudOf "$name")/"
        done
    done
    echo "references written to $REF"
    exit 0
fi

# OpenFOAM v2606 with PIMPLE solvePrimaryRegion false: only the cloud runs
# on the gas, and v2606 then evolves the finite-area models directly (v2412
# evolves them only through their boundary conditions, so the film stays as
# it started). The absorb case to 0.05 s with a v2606 banner, against what
# OpenFOAM v2606 computed (data/filmCloudV2412/primaryOff2606, film fields
# and parcels at 0.05). Must-fail control: the same case under a v2412
# banner (the film does not move).
END_OFF=0.05
primaryOffCase() {  # dir version
    makeVariant "$1" absorb
    sed -i 's/endTime 0.3;/endTime 0.05;/; s/writeInterval 0.1;/writeInterval 0.05;/' "$1/system/controlDict"
    sed -i "1i // OpenFOAM $2 case (Version: $2)" "$1/system/controlDict"
    sed -i 's/^PIMPLE { /PIMPLE { solvePrimaryRegion false; /' "$1/system/fvSolution"
    grep -q "solvePrimaryRegion false" "$1/system/fvSolution" || { echo "primaryOffCase: PIMPLE not found"; exit 1; }
}
if [ "${MAKE_REFERENCE_2606:-}" = 1 ]; then
    of=$WORK/primaryOff_of
    primaryOffCase "$of" v2606
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        kinematicParcelFoam > log.run 2>&1) || { echo "primaryOff: OpenFOAM v2606 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}/primaryOff2606"
    mkdir -p "$REF/primaryOff2606/finite-area" "$REF/primaryOff2606/lagrangian/kinematicCloud"
    for f in $FILM_FIELDS; do cp "$of/$END_OFF/finite-area/$f" "$REF/primaryOff2606/finite-area/"; done
    for f in $CLOUD_FILES; do cp "$of/$END_OFF/lagrangian/kinematicCloud/$f" "$REF/primaryOff2606/lagrangian/kinematicCloud/"; done
    echo "v2606 reference written to $REF/primaryOff2606"
    exit 0
fi

# runCase dir: mesh, finite-area mesh and run with Vela. Not -strict: the
# tutorial-form keys regionFaMaxCo and div(faceAreaNormals) are read by
# OpenFOAM v2412 but have no effect on these cases.
runCase() {
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" -case . > log.run 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

compareCase() {  # label case-dir name
    local label=$1 d=$2 name=$3 ok=0
    echo "-- $label"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END" "$REF/$name" "$TOL" $GAS_FIELDS || ok=1
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END/finite-area" "$REF/$name/finite-area" "$TOL" $FILM_FIELDS || ok=1
    local cl
    cl=$(cloudOf "$name")
    python3 "$CLOUD" "$REF/$name/lagrangian/$cl" "$d/$END/lagrangian/$cl" "$TOL" positions,U,d || ok=1
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}

fail=0
for name in $CASES; do
    makeVariant "$WORK/$name" "$name"
    runCase "$WORK/$name" || { fail=1; continue; }
    compareCase "$name" "$WORK/$name" "$name" || fail=1
done

# Decomposed: the reacting case on 4 processors (simple 2 2 1: two of them
# hold none of the film, and the film flows across the processor edge
# between the other two), against OpenFOAM v2412's own 4-processor run
# (stored per processor in data/filmCloudV2412/reacting_np4, at its last
# time 0.299751: the decomposed run's adjustable steps end there). A v2412
# banner on controlDict lets decomposePar split the finite-area mesh.
# This checks that every processor runs the film's solves and limitHeight's
# reduced count together, and v2412's processor coupling of the film's
# velocity solve (v1912's differs: 3e-5 off where the film crosses).
END_PAR=0.299751
decomposedCase() {  # dir
    local c=$1
    makeVariant "$c" reacting
    sed -i '1i /*  | Version:  v2412 |  */' "$c/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n' \
        > "$c/system/decomposeParDict"
}
compareDecomposed() {  # label dir
    local label=$1 d=$2 ok=0 r
    echo "-- $label"
    for r in 0 1 2 3; do
        local got=$d/processor$r/$END_PAR ref=$REF/reacting_np4/processor$r
        python3 "$FIELDS" "$got" "$ref" "$TOL" $GAS_FIELDS | sed "s/^/  processor $r /" || ok=1
        python3 "$FIELDS" "$got/finite-area" "$ref/finite-area" "$TOL" $FILM_FIELDS | sed "s/^/  processor $r /" || ok=1
        if [ -d "$ref/lagrangian/reactingCloud1" ]; then
            python3 "$CLOUD" "$ref/lagrangian/reactingCloud1" "$got/lagrangian/reactingCloud1" "$TOL" positions,U,d ||
                ok=1
        fi
    done
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}
runDecomposed() {  # dir
    local c=$1
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel > log.run 2>&1 < /dev/null) ||
        { echo "vela -parallel failed in $c"; tail -20 "$c/log.run"; return 1; }
}
if ! command -v mpirun > /dev/null; then
    echo "-- reacting, 4 processors: SKIPPED (mpirun not found)"
else
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    decomposedCase "$WORK/reacting_np4"
    if runDecomposed "$WORK/reacting_np4"; then
        compareDecomposed "reacting, 4 processors" "$WORK/reacting_np4" || fail=1
    else
        fail=1
    fi
    ctl=$WORK/reacting_np4_control
    decomposedCase "$ctl"
    sed -i 's/regionFaMaxCo 0.02;/regionFaMaxCo 0.021;/' "$ctl/system/controlDict"
    if runDecomposed "$ctl"; then
        if compareDecomposed "control" "$ctl" > "$ctl/compare.log" 2>&1; then
            cat "$ctl/compare.log"; echo "must-fail control (4 processors, regionFaMaxCo 0.021) PASSED"; fail=1
        else
            echo "must-fail control (4 processors, regionFaMaxCo 0.02 -> 0.021): FAIL as required"
        fi
    else
        fail=1
    fi
fi

comparePrimaryOff() {  # label dir
    local label=$1 d=$2 ok=0
    echo "-- $label"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END_OFF/finite-area" "$REF/primaryOff2606/finite-area" "$TOL" $FILM_FIELDS || ok=1
    python3 "$CLOUD" "$REF/primaryOff2606/lagrangian/kinematicCloud" "$d/$END_OFF/lagrangian/kinematicCloud" "$TOL" \
        positions,U,d || ok=1
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}
primaryOffCase "$WORK/primaryOff2606" v2606
if runCase "$WORK/primaryOff2606"; then
    comparePrimaryOff "v2606, solvePrimaryRegion false" "$WORK/primaryOff2606" || fail=1
else
    fail=1
fi
ctl=$WORK/primaryOff2606_control
primaryOffCase "$ctl" v2412
if runCase "$ctl"; then
    if comparePrimaryOff "control" "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control (solvePrimaryRegion false under v2412) PASSED"; fail=1
    else
        echo "must-fail control (solvePrimaryRegion false, v2606 -> v2412 banner): FAIL as required"
    fi
else
    fail=1
fi

# must-fail controls: name file sed-expression label
control() {
    local name=$1 file=$2 expr=$3 label=$4
    local ctl=$WORK/${name}_control
    makeVariant "$ctl" "$name"
    cp "$ctl/$file" "$ctl/$file.orig"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$ctl/$file.orig"; then
        echo "must-fail control ($label): the perturbation did not apply"; fail=1; return
    fi
    rm -f "${ctl:?}/${file:?}.orig"
    runCase "$ctl" || { fail=1; return; }
    if compareCase "control ($label)" "$ctl" "$name" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required"
    fi
}
control absorb system/faOptions 's/max 0.00025;/max 0.00026;/' "limitHeight max 2.5e-4 -> 2.6e-4"
control bounce constant/kinematicCloudProperties 's/injectionOffset 1.5;/injectionOffset 1.6;/' \
    "injectionOffset 1.5 -> 1.6"
control reacting system/controlDict 's/regionFaMaxCo 0.02;/regionFaMaxCo 0.021;/' "regionFaMaxCo 0.02 -> 0.021"
control splash constant/reactingCloud1Properties 's/Cf 0.6;/Cf 0.61;/' "splashBai Cf 0.6 -> 0.61"

[ $fail = 0 ] && echo "v2412 cloud-film coupling validation: PASS" ||
    { echo "v2412 cloud-film coupling validation: FAIL"; exit 1; }
