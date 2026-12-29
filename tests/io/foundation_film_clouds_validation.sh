#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's clouds fvModel in a multicomponentFluid
# region of a foamMultiRun case and the cloud's film transfer (cloud
# surfaceFilmModel cloudFilmTransfer, film fvModel filmCloudTransfer) against
# stored OpenFOAM 13 results: the foundationMulticomponentRegion case with a
# one-way reactingCloud in the air box. A reactingLookupTableInjection
# (randomise yes: the cloud generator picks the injector) throws water drops
# at the film surface; the drops absorbed into the film bring their mass,
# their momentum relative to the wall velocity (film-normal part into the
# film pressure) and their liquid sensible enthalpy into the film.
# The water film runs down an aluminium panel that starts at 330 K; its
# mappedFilmSurface is coupled to the air box's mappedExtrudedWall: box U
# mappedValue (film surface velocity), film U filmSurfaceVelocity (Cs drag),
# film p mappedFilmPressure (box pressure), coupledTemperature on both sides
# of both interfaces. The box is OpenFOAM 13's buoyant transient multicomponentFluid
# (perfect gas, constant properties per specie, laminar) with the tutorial's hydrostaticInitialisation
# (ph_rgh, also compared) and prghTotalHydrostaticPressure inlet/outlet.
# 5 fixed steps of 1e-4 s; tolerance 1e-9 (T and the species relative to
# their change from the initial values); the drops reach the film in the
# second step.
# A second run tilts gravity so that the film hangs under the panel and
# starts at 6e-4 m, above the dripping ejection's deltaStable 5e-4: the film
# drips into the cloud (film and box fields, and the number of dripped
# parcels, compared with OpenFOAM 13's; this run's film takes the plain
# Gauss gradient instead of filmGauss). A third run splashes the drops
# (interactionType splashBai: OpenFOAM 13's draws from the cloud generator
# and its tangent directions; the splash parcels' count compared).
# A fourth run couples the cloud both ways (coupled yes,
# cellValueSourceCorrection, RanzMarshall heat transfer, liquidEvaporation):
# its mass, momentum, species and energy sources enter the air's rhoEqn,
# p_rgh, U, Yi and he equations.
# A restart run (the coupled run stopped after 3 steps and restarted from
# its written time, parcels included: OpenFOAM 13 keeps no mass0 for
# reacting parcels) against OpenFOAM 13's restart from its own written time.
# Must-fail control: drop velocity towards the film 20 -> 20.2 m/s.
# Decomposed runs (mpirun -parallel on 2 processors; MPIRUN overrides the
# launcher) against OpenFOAM 13's own decomposed runs, which differ from its
# serial one (each processor draws its own injectors; the film's processor
# faces): "par" splits every region alike (method simple, n (2 1 1)), "cross"
# splits the film (1 2 1) and the box (2 1 1), so most film surface faces
# and their box faces are on different processors. Each region is
# decomposed and reconstructed on its own (one-region cases of its mesh and
# 0/ fields). Tolerance 1e-7 in "par": OpenFOAM 13's own box velocity at
# the two cells either side of the processor boundary next to the film
# moves by 4e-11 (4e-8 of the largest velocity) from the first step when the
# film's processor boundary lies on the box's, and only then (VelaCFD's run
# matches OpenFOAM 13's "cross" and serial runs there to round-off).
#
# The meshes (box blockMesh, panel and film extruded by OpenFOAM 13's
# extrudeToRegionMesh, the box/film coupling set by foamDictionary as in the
# tutorial) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_film_clouds_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_film_clouds_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_film_clouds_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFilmClouds"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_CLOUDS_TOL:-1e-9}
END=0.0005
FILM_NAMES="delta alpha U phi alphaRhoPhi T@300"
BOX_NAMES="U p_rgh phi T@300 H2O@0.01 O2@0.23"
MESH="points faces owner neighbour boundary"
PAR_CASES=${VELA_FILM_CLOUDS_PAR_CASES-par:2_1_1:2_1_1 cross:2_1_1:1_2_1}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

solvers() {  # tolerance-tight solver entries for the given field regexes
    for r in "$@"; do
        printf '    "%s" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }\n' "$r"
    done
}

setUp() {  # dir [drop velocity] [drip|splash|coupled]
    local c=$1 cs=0.005 h2o=0.05 ud=${2:-20} gz=0 delta0=0 eject= hit="interactionType absorb;" coupled=no ui=cell htm=none pcm=none extra=
    # drip: gravity tilted so that the film hangs under the panel, a film
    # thicker than deltaStable at the start, and dripping ejection on.
    if [ "${3:-}" = drip ]; then
        gz=-3 delta0=6e-4
        eject=" ejection { model dripping; drippingCoeffs { deltaStable 5e-4; minParticlesPerParcel 1; parcelDistribution { type fixedValue; value 5e-4; } } }"
    fi
    # splash: splashBai (Bai and Gosman): dry splashes on the bare panel,
    # bounces, spreads and wet splashes where the inlet's film has come.
    # coupled: the drops' mass, momentum and energy go into the air too
    # (cellValueSourceCorrection, U interpolated cellPoint).
    # The drops also take heat from the air and evaporate.
    if [ "${3:-}" = coupled ]; then
        coupled=yes ui=cellPoint htm=RanzMarshall pcm=liquidEvaporation
        extra="RanzMarshallCoeffs { BirdCorrection true; }
    liquidEvaporationCoeffs { enthalpyTransfer enthalpyDifference; activeLiquids (H2O); }"
    fi
    [ "${3:-}" = splash ] && hit="interactionType splashBai; deltaWet 2e-4; Adry 2630; Awet 1320; Cf 0.6;"
    rm -rf "$c"
    for d in 0/box 0/film 0/panel constant/box constant/film constant/panel system/box system/film system/panel; do
        mkdir -p "$c/$d"
    done
    # The air box: x side strip, inlet span, side strip; y down the panel;
    # z from the window (z = 0) to the film side (z = 0.02).
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0.02) (0.125 0 0.02) (0.625 0 0.02) (0.75 0 0.02)
    (0 1 0.02) (0.125 1 0.02) (0.625 1 0.02) (0.75 1 0.02)
    (0 0 0) (0.125 0 0) (0.625 0 0) (0.75 0 0)
    (0 1 0) (0.125 1 0) (0.625 1 0) (0.75 1 0)
);
blocks
(
    hex (0 1 9 8 4 5 13 12) (3 4 24) simpleGrading (1 1 1)
    hex (1 2 10 9 5 6 14 13) (12 4 24) simpleGrading (1 1 1)
    hex (2 3 11 10 6 7 15 14) (3 4 24) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((5 6 14 13)); }
    outlet { type patch; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }
    sides { type patch; faces ((8 0 4 12) (15 7 3 11) (13 5 4 12) (15 7 6 14)); }
    film { type wall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6)); }
    window { type wall; faces ((8 12 13 9) (9 13 14 10) (10 14 15 11)); }
);
EOF2
    } > "$c/system/box/blockMeshDict"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region panel;
patches (film);
adaptMesh no;
regionPatchTypes (wall);
regionPatchNames (filmWall);
regionOppositePatchTypes (wall);
regionOppositePatchNames (insulatedWall);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.002; }
EOF2
    } > "$c/system/extrudeToRegionMeshDict.panel"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region film;
patches (filmWall);
adaptMesh yes;
patchTypes (mappedWall);
patchNames (wall);
regionPatchTypes (mappedFilmWall);
regionPatchNames (wall);
regionOppositePatchTypes (patch);
regionOppositePatchNames (surface);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.01; }
EOF2
    } > "$c/system/extrudeToRegionMeshDict.film"
    # Air box fields.
    field "$c/0/box/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "\"(inlet|outlet)\" { type inletOutlet; inletValue uniform 300; value uniform 300; }" \
        "sides { type zeroGradient; }" "film { type coupledTemperature; value uniform 300; }" \
        "window { type zeroGradient; }"
    field "$c/0/box/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "\"(inlet|outlet)\" { type pressureInletOutletVelocity; value uniform (0 0 0); }" \
        "sides { type noSlip; }" "film { type mappedValue; value uniform (0 0 0); }" \
        "window { type noSlip; }"
    field "$c/0/box/H2O" volScalarField "[0 0 0 0 0 0 0]" "uniform 0.01" \
        "\"(inlet|outlet)\" { type inletOutlet; inletValue uniform 0.02; value uniform 0.01; }" \
        "\"(sides|film)\" { type zeroGradient; }" "window { type fixedValue; value uniform $h2o; }"
    field "$c/0/box/O2" volScalarField "[0 0 0 0 0 0 0]" "uniform 0.23" \
        "\"(inlet|outlet)\" { type inletOutlet; inletValue uniform 0.22; value uniform 0.23; }" \
        "\"(sides|film)\" { type zeroGradient; }" "window { type fixedValue; value uniform 0.2; }"
    field "$c/0/box/N2" volScalarField "[0 0 0 0 0 0 0]" "uniform 0.76" \
        "\"(inlet|outlet)\" { type inletOutlet; inletValue uniform 0.76; value uniform 0.76; }" \
        "\"(sides|film)\" { type zeroGradient; }" "window { type fixedValue; value uniform 0.75; }"
    field "$c/0/box/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\".*\" { type calculated; value uniform 1e5; }"
    field "$c/0/box/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 0" \
        "\"(inlet|outlet)\" { type prghTotalHydrostaticPressure; value uniform 0; }" \
        "\"(sides|film|window)\" { type fixedFluxPressure; }"
    field "$c/0/box/ph_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 0" \
        "inlet { type fixedFluxPressure; value uniform 0; }" \
        "outlet { type fixedValue; value uniform 0; }" \
        "\"(sides|film|window)\" { type fixedFluxPressure; }"
    # Film fields.
    field "$c/0/film/delta" volScalarField "[0 1 0 0 0 0 0]" "uniform $delta0" \
        "inlet { type fixedValue; value uniform 1e-3; }" \
        "outlet { type zeroGradient; }" "sides { type zeroGradient; }" \
        "wall { type filmContactAngle; contactAngle { type gravitational; theta0 70; thetaAdv 90; thetaRec 50; gTheta 0.1; } value uniform 0; }" \
        "surface { type zeroGradient; }"
    field "$c/0/film/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "inlet { type fixedValue; value uniform (0 -0.075 0); }" \
        "outlet { type zeroGradient; }" "sides { type noSlip; }" "wall { type noSlip; }" \
        "surface { type filmSurfaceVelocity; Cs $cs; value uniform (0 0 0); }"
    field "$c/0/film/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\"(inlet|outlet|sides|wall)\" { type zeroGradient; }" \
        "surface { type mappedFilmPressure; value uniform 1e5; }"
    field "$c/0/film/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "inlet { type fixedValue; value uniform 300; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "\"(wall|surface)\" { type coupledTemperature; value uniform 300; }"
    field "$c/0/panel/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 330" \
        "\"(inlet|outlet|sides)\" { type zeroGradient; }" \
        "wall { type coupledTemperature; value uniform 330; }" \
        "insulatedWall { type zeroGradient; }"
    for r in box film; do
        { header uniformDimensionedVectorField g
          printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 %s);\n' "$gz"
        } > "$c/constant/$r/g"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/$r/momentumTransport"
    done
    { header dictionary fvModels; echo 'clouds { type clouds; libs ("liblagrangianParcel.so"); }'; } \
        > "$c/constant/box/fvModels"
    { header dictionary fvModels; echo "filmCloudTransfer { type filmCloudTransfer;$eject }"; } > "$c/constant/film/fvModels"
    { header dictionary cloudProperties
      cat <<EOF2
type reactingCloud;
libs ("libfilmCloudTransfer.so");
solution
{
    coupled $coupled; transient yes; cellValueSourceCorrection $coupled; maxCo 0.3;
    sourceTerms
    {
        schemes
        {
            rho explicit 1; U explicit 1; Yi explicit 1; h explicit 1; radiation explicit 1;
        }
    }
    interpolationSchemes { rho cell; U $ui; mu cell; T cell; Cp cell; kappa cell; p cell; }
    integrationSchemes { U Euler; T analytical; }
}
constantProperties { rho0 1000; T0 300; Cp0 4187; constantVolume false; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type reactingLookupTableInjection; uniformParcelSize volume; SOI 0;
            inputFile "parcelInjectionProperties"; duration 1; parcelsPerSecond 10000; randomise true;
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    heatTransferModel $htm;
    compositionModel singlePhaseMixture;
    phaseChangeModel $pcm;
    stochasticCollisionModel none;
    surfaceFilmModel cloudFilmTransfer;
    radiation off;
    standardWallInteractionCoeffs { type rebound; }
    singlePhaseMixtureCoeffs { phases ( liquid { H2O 1; } ); }
    cloudFilmTransferCoeffs { $hit }
    $extra
}
cloudFunctions {}
EOF2
    } > "$c/constant/box/cloudProperties"
    # Position, U, d, rho, mDot, T, Cp, Y of each injector (drops warmer
    # than the film, off the box's face planes).
    { header scalarField parcelInjectionProperties
      printf '(\n'
      printf '    (0.3 0.6 0.0146) (0 -1 %s) 0.001 1000 0.002 310 4187 (1)\n' "$ud"
      printf '    (0.45 0.35 0.0146) (0.5 0 %s) 0.0015 1000 0.003 305 4187 (1)\n' "$ud"
      printf '    (0.2 0.85 0.0146) (0 0 %s) 0.0008 1000 0.001 315 4187 (1)\n' "$ud"
      printf ');\n'
    } > "$c/constant/box/parcelInjectionProperties"
    { header uniformDimensionedScalarField pRef
      printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 101325;\n'
    } > "$c/constant/box/pRef"
    { header uniformDimensionedScalarField hRef
      printf 'dimensions [0 1 0 0 0 0 0];\nvalue 0;\n'
    } > "$c/constant/box/hRef"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
species (N2 O2 H2O);
defaultSpecie N2;
liquids { H2O; }
solids {}
N2
{
    specie { molWeight 28.0134; }
    thermodynamics { Cp 1040; hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
O2
{
    specie { molWeight 31.9988; }
    thermodynamics { Cp 920; hf 0; }
    transport { mu 2.0e-05; Pr 0.72; }
}
H2O
{
    specie { molWeight 18.0153; }
    thermodynamics { Cp 1860; hf -1.3e7; }
    transport { mu 1.0e-05; Pr 0.9; }
}
EOF2
    } > "$c/constant/box/physicalProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy;
}
mixture { H2O; }
sigma { type constant; sigma 0.07; }
deltaWet 1e-8;
EOF2
    } > "$c/constant/film/physicalProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 27; }
    equationOfState { rho 2700; }
    transport { kappa 200; }
    thermodynamics { hf 0; Cv 900; }
}
EOF2
    } > "$c/constant/panel/physicalProperties"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none; div(phi,U) Gauss upwind; div(phi,K) Gauss upwind; div(phi,Yi_h) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/box/fvSchemes"
    { header dictionary fvSolution
      printf 'solvers\n{\n    "rho.*" { solver diagonal; }\n'
      printf '    "(p_rgh.*|ph_rgh)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }\n'
      solvers "(U|h|Yi).*"
      cat <<'EOF2'
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; hydrostaticInitialisation yes; nHydrostaticCorrectors 5; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/box/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default filmGauss linear; }
divSchemes
{
    default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/film/fvSchemes"
    # The dripping run takes the plain Gauss gradient (as the cylinder
    # tutorials): the film patches then add Sf*value, not filmGauss's form.
    if [ "${3:-}" = drip ]; then
        sed -i 's/default filmGauss linear;/default Gauss linear;/' "$c/system/film/fvSchemes"
    fi
    { header dictionary fvSolution
      printf 'solvers\n{\n'; solvers "alpha.*" "(U|e).*"
      cat <<'EOF2'
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/film/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/panel/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
EOF2
    } > "$c/system/panel/fvSolution"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
regionSolvers { film film; panel solid; box multicomponentFluid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
}

decomposeParDict() {  # file n
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "${2//_/ }"
    } > "$1"
}

regionN() {  # region box-n film-n: the decomposition of the region
    case $1 in film) echo "$3" ;; *) echo "$2" ;; esac
}

MID=0.0003
stopAtMid() {  # dir: stop after 3 steps, writing then
    sed -i "s/endTime $END;/endTime $MID;/; s/writeInterval 5;/writeInterval 3;/" "$1/system/controlDict"
}
restartFromMid() {  # dir: go on from the latest time to END, writing there
    sed -i "s/startFrom startTime;/startFrom latestTime;/; s/endTime $MID;/endTime $END;/; s/writeInterval 3;/writeInterval 1;/" \
        "$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for r in box film panel; do mkdir -p "$REF/$r" "$REF/mesh/$r"; done
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh -region box > log.blockMesh 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDict.panel -region box > log.extrude.panel 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDict.film -region panel > log.extrude.film 2>&1 &&
        foamDictionary -set "entry0/film/type=mappedExtrudedWall, entry0/film/neighbourRegion=film, entry0/film/neighbourPatch=surface, entry0/film/isExtrudedRegion=no" \
            constant/box/polyMesh/boundary > log.dict.box 2>&1 &&
        foamDictionary -set "entry0/surface/type=mappedFilmSurface, entry0/surface/neighbourRegion=box, entry0/surface/neighbourPatch=film, entry0/surface/isExtrudedRegion=yes" \
            constant/film/polyMesh/boundary > log.dict.film 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/ref/$END/film/$f" > "$REF/film/$f.gz"; done
    for f in U p_rgh phi T H2O O2; do gzip -9 -n -c "$WORK/ref/$END/box/$f" > "$REF/box/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/0/box/ph_rgh" > "$REF/box/ph_rgh.gz"
    gzip -9 -n -c "$WORK/ref/$END/panel/T" > "$REF/panel/T.gz"
    for r in box film panel; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    # The dripping and splashing runs on the same meshes, with the number of
    # parcels that dripped or splashed.
    for v in drip splash coupled; do
        setUp "$WORK/$v" 20 $v
        mkdir -p "$REF/$v/film" "$REF/$v/box"
        for r in box film panel; do cp -r "$WORK/ref/constant/$r/polyMesh" "$WORK/$v/constant/$r/"; done
        (cd "$WORK/$v" && foamMultiRun > log.foamMultiRun 2>&1) ||
            { tail -20 "$WORK/$v/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
        for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/$v/$END/film/$f" > "$REF/$v/film/$f.gz"; done
        for f in U p_rgh phi T H2O O2; do gzip -9 -n -c "$WORK/$v/$END/box/$f" > "$REF/$v/box/$f.gz"; done
        key="New film detached parcels"
        [ $v = splash ] && key="New film splash parcels"
        [ $v = coupled ] && key="Current number of parcels"
        grep "$key" "$WORK/$v/log.foamMultiRun" | tail -1 | awk '{print $NF}' > "$REF/$v/parcels"
    done
    # The restart run: the coupled run to MID, then restarted to END.
    setUp "$WORK/restart" 20 coupled
    mkdir -p "$REF/restart/film" "$REF/restart/box"
    for r in box film panel; do cp -r "$WORK/ref/constant/$r/polyMesh" "$WORK/restart/constant/$r/"; done
    stopAtMid "$WORK/restart"
    (cd "$WORK/restart" && foamMultiRun > log.foamMultiRun.1 2>&1) ||
        { tail -20 "$WORK/restart/log.foamMultiRun.1"; echo "OpenFOAM failed"; exit 1; }
    restartFromMid "$WORK/restart"
    (cd "$WORK/restart" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK/restart/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/restart/$END/film/$f" > "$REF/restart/film/$f.gz"; done
    for f in U p_rgh phi T H2O O2; do gzip -9 -n -c "$WORK/restart/$END/box/$f" > "$REF/restart/box/$f.gz"; done
    grep "Current number of parcels" "$WORK/restart/log.foamMultiRun" | tail -1 | awk '{print $NF}' > "$REF/restart/parcels"
    # Decomposed runs: OpenFOAM 13's decomposePar takes system/decomposeParDict
    # for every region, so each region is decomposed with its own in turn.
    for e in $PAR_CASES; do
        IFS=: read -r k nb nf <<< "$e"
        c="$WORK/ref-$k"
        rm -rf "$c"; cp -r "$WORK/ref" "$c"; rm -rf "$c"/0.0* "$c"/processor*
        mkdir -p "$REF/$k/film" "$REF/$k/box"
        for r in box film panel; do
            decomposeParDict "$c/system/decomposeParDict" "$(regionN $r "$nb" "$nf")"
            (cd "$c" && decomposePar -region $r > log.decomposePar.$r 2>&1) ||
                { tail -20 "$c/log.decomposePar.$r"; echo "OpenFOAM failed"; exit 1; }
        done
        (cd "$c" && $MPIRUN -np 2 foamMultiRun -parallel > log.foamMultiRun 2>&1 < /dev/null &&
            reconstructPar -allRegions -latestTime -noLagrangian > log.reconstructPar 2>&1) ||
            { tail -20 "$c"/log.*; echo "OpenFOAM failed"; exit 1; }
        for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$c/$END/film/$f" > "$REF/$k/film/$f.gz"; done
        for f in U p_rgh phi T H2O O2; do gzip -9 -n -c "$c/$END/box/$f" > "$REF/$k/box/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in box film panel; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir [reference subdirectory] [tolerance]
    local ref=$WORK/reference${2:+/$2} tol=${3:-$TOL}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$ref/film" "$tol" $FILM_NAMES &&
        python3 "$FIELDS" "$1/$END/box" "$ref/box" "$tol" $BOX_NAMES || return 1
    [ -n "${2:-}" ] && return 0
    python3 "$FIELDS" "$1/0/box" "$WORK/reference/box0" "$TOL" ph_rgh &&
        python3 "$FIELDS" "$1/$END/panel" "$WORK/reference/panel" "$TOL" T@300
}

rm -rf "$WORK/reference"
for r in box film panel; do mkdir -p "$WORK/reference/$r"; done
for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/film/$f.gz" > "$WORK/reference/film/$f"; done
for f in U p_rgh phi T H2O O2; do gunzip -c "$REF/box/$f.gz" > "$WORK/reference/box/$f"; done
for v in drip splash coupled restart; do
    mkdir -p "$WORK/reference/$v/film" "$WORK/reference/$v/box"
    for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/$v/film/$f.gz" > "$WORK/reference/$v/film/$f"; done
    for f in U p_rgh phi T H2O O2; do gunzip -c "$REF/$v/box/$f.gz" > "$WORK/reference/$v/box/$f"; done
done
for e in $PAR_CASES; do
    k=${e%%:*}
    mkdir -p "$WORK/reference/$k/film" "$WORK/reference/$k/box"
    for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/$k/film/$f.gz" > "$WORK/reference/$k/film/$f"; done
    for f in U p_rgh phi T H2O O2; do gunzip -c "$REF/$k/box/$f.gz" > "$WORK/reference/$k/box/$f"; done
done
mkdir -p "$WORK/reference/box0"
gunzip -c "$REF/box/ph_rgh.gz" > "$WORK/reference/box0/ph_rgh"
gunzip -c "$REF/panel/T.gz" > "$WORK/reference/panel/T"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS film clouds"; else echo "FAIL film clouds"; fail=1; fi
# Dripping: the film hangs under the panel (gravity tilted) and starts
# thicker than deltaStable, so every film cell drips into the cloud.
# Splashing: splashBai instead of absorb. Coupled: a two-way cloud whose
# drops also heat up and evaporate.
for v in drip splash coupled; do
    setUp "$WORK/$v" 20 $v
    runVela "$WORK/$v"
    key="- parcels ejected"
    [ $v = splash ] && key="- new splash parcels"
    [ $v = coupled ] && key="Current number of parcels"
    np=$(grep -- "$key" "$WORK/$v/log.vela" | tail -1 | awk '{print $NF}')
    # The splashes leave films of 1e-7 m on the dry panel, whose velocity
    # (a balance of large drop momenta and wall drag) amplifies round-off
    # to ~2e-9: 10x the tolerance there.
    tol=$TOL
    [ $v = splash ] && tol=$(python3 -c "print(10*$TOL)")
    if compare "$WORK/$v" $v "$tol" && [ "$np" = "$(cat "$REF/$v/parcels")" ]; then
        echo "PASS film $v ($np parcels)"
    else
        echo "FAIL film $v (parcels: $np, OpenFOAM $(cat "$REF/$v/parcels"))"; fail=1
    fi
done
# Restart: the coupled run stopped at MID and restarted from what it wrote
# there (fields and parcels), against OpenFOAM 13's own restart.
setUp "$WORK/restart" 20 coupled
stopAtMid "$WORK/restart"
runVela "$WORK/restart"
mv "$WORK/restart/log.vela" "$WORK/restart/log.vela.1"
restartFromMid "$WORK/restart"
runVela "$WORK/restart"
np=$(grep -- "Current number of parcels" "$WORK/restart/log.vela" | tail -1 | awk '{print $NF}')
if compare "$WORK/restart" restart && [ "$np" = "$(cat "$REF/restart/parcels")" ]; then
    echo "PASS film restart ($np parcels)"
else
    echo "FAIL film restart (parcels: $np, OpenFOAM $(cat "$REF/restart/parcels"))"; fail=1
fi
# Decomposed: each region through a one-region case (its mesh, 0/ fields
# and decomposeParDict) for vela decomposePar and reconstructPar.
regionCase() {  # case region work-dir
    rm -rf "$3"; mkdir -p "$3/system" "$3/constant" "$3/0"
    cp "$1/system/controlDict" "$3/system/"
    ln -s "$1/constant/$2/polyMesh" "$3/constant/polyMesh"
}
for e in $PAR_CASES; do
    IFS=: read -r k nb nf <<< "$e"
    c="$WORK/parallel-$k"
    setUp "$c"
    for r in box film panel; do
        mkdir -p "$c/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$c/constant/$r/polyMesh/$f"; done
        t="$c/decompose-$r"
        regionCase "$c" $r "$t"
        cp "$c/0/$r/"* "$t/0/"
        decomposeParDict "$t/system/decomposeParDict" "$(regionN $r "$nb" "$nf")"
        (cd "$t" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
            { tail -n 20 "$t/log.decomposePar"; echo "FAIL film clouds $k: decomposePar $r"; exit 1; }
        for p in 0 1; do
            mkdir -p "$c/processor$p/constant/$r" "$c/processor$p/0"
            mv "$t/processor$p/constant/polyMesh" "$c/processor$p/constant/$r/"
            mv "$t/processor$p/0" "$c/processor$p/0/$r"
        done
    done
    (cd "$c" && $MPIRUN -np 2 "$BUILD/vela" -parallel -strict -case "$c" > log.vela 2>&1 < /dev/null) ||
        { tail -n 20 "$c/log.vela"; echo "FAIL film clouds $k on 2 processors"; exit 1; }
    for r in box film; do
        t="$c/reconstruct-$r"
        regionCase "$c" $r "$t"
        for p in 0 1; do
            mkdir -p "$t/processor$p/constant"
            ln -s "$c/processor$p/constant/$r/polyMesh" "$t/processor$p/constant/polyMesh"
            cp -r "$c/processor$p/$END/$r" "$t/processor$p/$END"
            rm -rf "$t/processor$p/$END/lagrangian"
        done
        (cd "$t" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$t/log.reconstructPar"; echo "FAIL film clouds $k: reconstructPar $r"; exit 1; }
        mkdir -p "$c/$END"; rm -rf "${c:?}/$END/$r"; mv "$t/$END" "$c/$END/$r"
    done
    tol=$TOL
    [ $k = par ] && tol=1e-7
    if compare "$c" $k "$tol"; then
        echo "PASS film clouds $k on 2 processors (box $nb, film $nf)"
    else
        echo "FAIL film clouds $k on 2 processors"; fail=1
    fi
done
setUp "$WORK/control" 20.2
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (drop velocity 20 -> 20.2 m/s)"
fi
[ "$fail" = 0 ] && echo "== foundation film clouds validation: PASS" ||
    { echo "== foundation film clouds validation: FAIL"; exit 1; }
