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
# 0.3 s; U, p, the film fields and the parcels (matched by origId) must
# agree within 1e-8 of their largest reference value (they agree to ~1e-13).
# This also covers v2412 coneInjection's injector order (shuffled with the
# cloud's random numbers before each parcel).
# Must-fail controls: absorb with limitHeight max 2.6e-4 and bounce with
# injectionOffset 1.6 must FAIL against the references.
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

GAS_FIELDS="U p"
FILM_FIELDS="hf_film Uf_film pf_film phif_film phi2s_film"
CLOUD_FILES="positions origId U d"
CASES="absorb bounce"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for name in $CASES; do
        of=$WORK/${name}_of
        makeCase "$of" "$name"
        (cd "$of" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
            kinematicParcelFoam > log.run 2>&1) || { echo "$name: OpenFOAM v2412 failed (see $of)"; exit 1; }
        rm -rf "${REF:?}/${name:?}"
        mkdir -p "$REF/$name/finite-area" "$REF/$name/lagrangian/kinematicCloud"
        for f in $GAS_FIELDS; do cp "$of/$END/$f" "$REF/$name/"; done
        for f in $FILM_FIELDS; do cp "$of/$END/finite-area/$f" "$REF/$name/finite-area/"; done
        for f in $CLOUD_FILES; do cp "$of/$END/lagrangian/kinematicCloud/$f" "$REF/$name/lagrangian/kinematicCloud/"; done
    done
    echo "references written to $REF"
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
    python3 "$CLOUD" "$REF/$name/lagrangian/kinematicCloud" "$d/$END/lagrangian/kinematicCloud" "$TOL" positions,U,d ||
        ok=1
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}

fail=0
for name in $CASES; do
    makeCase "$WORK/$name" "$name"
    runCase "$WORK/$name" || { fail=1; continue; }
    compareCase "$name" "$WORK/$name" "$name" || fail=1
done

# must-fail controls: name file sed-expression label
control() {
    local name=$1 file=$2 expr=$3 label=$4
    local ctl=$WORK/${name}_control
    makeCase "$ctl" "$name"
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

[ $fail = 0 ] && echo "v2412 cloud-film coupling validation: PASS" ||
    { echo "v2412 cloud-film coupling validation: FAIL"; exit 1; }
