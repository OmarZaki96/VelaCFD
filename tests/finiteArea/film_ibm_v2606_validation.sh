#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2606's kinematicThinFilmIBM: a liquid film on
# a velocityFilmShell wall with immersed moving bodies (wipers) from
# constant/regionFaIBMProperties. CI has no OpenFOAM v2606, so the results
# are compared with what v2606 computed for the same case, stored in
# tests/finiteArea/data/filmIbmV2606 (17 digits).
#
# The case: an inclined glass plate (a box of 40 x 24 x 4 cells, the film on
# its bottom wall, found through the patch group `wall`), rain from the top
# patch (patchInjection, RosinRammler drops absorbed by the film), gravity
# down the slope and two closed boxes cutting the film:
#   wiper  rotatingMotion with a sine omega (v2606 integrates sine as the
#          cosine form at the two ends), the direct stencil weights
#   blade  rotatingMotion with a constant omega, inverse-distance weights
#          and stencilRadiusFactor 2
# Tight solver tolerances, 200 steps of 2e-4 s. The gas U and p, the film
# fields (hf, Uf, pf, Ustar) and faceType at 0.02 and 0.04 s must agree
# within 1e-8 of their largest reference value (they agree to ~5e-11).
# Must-fail controls: the wiper's sine scale 0.6 -> 0.61 and the blade's
# stencilRadiusFactor 2 -> 2.1 must FAIL against the references.
#
# Decomposed: the same case on 2 processors (simple, 2 1 1: the cut runs
# through both bodies' stencils), against OpenFOAM v2606's own 2-processor
# run, stored per processor in data/filmIbmV2606/np2 at 0.04 s. v2606 takes
# the stencil radius from every processor's forcing faces, searches every
# processor's film faces for donors, and orders a forcing face's donors as
# its mapDistribute does (its own processor's first). Faces are typed from
# internal edges only, so the forcing faces next to the cut differ from the
# serial run (OpenFOAM's serial and decomposed runs differ by O(1) in Uf).
# Must-fail control: the blade's stencilRadiusFactor 2 -> 2.1 on 2
# processors.
#
# DarcyWeisbachField (data/filmIbmV2606/dwf): the same case with friction
# DarcyWeisbach and a per-face friction factor field fdw (v2606's
# DarcyWeisbachField, read from 0/finite-area), which VelaCFD refused
# before. Must-fail control: fdw scaled by 1.01.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/finiteArea/film_ibm_v2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "film_ibm_v2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_ibm_v2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/filmIbmV2606"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-8}
TIMES="0.02 0.04"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    printf '// OpenFOAM v2606 case (Version: v2606)\nFoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# box obj x0 x1 y0 y1 z0 z1: a closed box, outward faces.
box() {
    cat <<EOF
v $1 $3 $5
v $2 $3 $5
v $2 $4 $5
v $1 $4 $5
v $1 $3 $6
v $2 $3 $6
v $2 $4 $6
v $1 $4 $6
f 1 4 3 2
f 5 6 7 8
f 1 2 6 5
f 2 3 7 6
f 3 4 8 7
f 4 1 5 8
EOF
}

makeCase() {
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0/finite-area" "$c/constant" "$c/system/finite-area"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0.12) (0.8 0 0.12) (0.8 0.5 0) (0 0.5 0)
    (0 0 0.4) (0.8 0 0.4) (0.8 0.5 0.4) (0 0.5 0.4)
);
blocks ( hex (0 1 2 3 4 5 6 7) (40 24 4) simpleGrading (1 1 1) );
edges ();
boundary
(
    glass { type wall; faces ((0 3 2 1)); }
    rain { type patch; faces ((4 5 6 7)); }
    sides { type patch; faces ((1 2 6 5) (0 4 7 3) (0 1 5 4) (3 7 6 2)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application kinematicParcelFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.04; deltaT 0.0002;
writeControl timeStep; writeInterval 100; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 3000; }
    "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 3000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary faMeshDefinition
      cat <<'EOF'
polyMeshPatches (wall);
boundary { edges { type patch; neighbourPolyPatch sides; } }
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
    div(phi2s_film,Ustar) Gauss upwind;
}
laplacianSchemes { default none; laplacian(hf_film) Gauss linear corrected; }
interpolationSchemes { default linear; }
lnGradSchemes { default corrected; }
fluxRequired { hf_film true; }
EOF
    } > "$c/system/finite-area/faSchemes"
    { header dictionary faSolution
      cat <<'EOF'
solvers { "(Uf_film|hf_film)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 3000; } }
PIMPLE { momentumPredictor true; nOuterCorr 2; nCorr 2; nFilmCorr 1; }
EOF
    } > "$c/system/finite-area/faSolution"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } > "$c/constant/g"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1.5e-05; rhoInf 1.2;'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    box 0.38 0.42 -0.02 0.42 -0.2 0.5 > "$c/constant/wiper.obj"
    box 0.64 0.67 0.18 0.56 -0.2 0.5 > "$c/constant/blade.obj"
    { header dictionary regionFaIBMProperties
      cat <<'EOF'
wiper
{
    surface "<constant>/wiper.obj";
    solidBodyMotionFunction rotatingMotion;
    origin (0.4 -0.02 0); axis (0 0 1);
    omega sine; frequency 3; amplitude 1; t0 -0.1; scale 0.6; level 0.3;
}
blade
{
    surface "<constant>/blade.obj";
    solidBodyMotionFunction rotatingMotion;
    origin (0.655 0.56 0); axis (0 0 1);
    omega 4;
    solveType invDistance;
    stencilRadiusFactor 2;
}
EOF
    } > "$c/constant/regionFaIBMProperties"
    { header dictionary kinematicCloudProperties
      cat <<'EOF'
solution
{
    active true; coupled no; transient yes; cellValueSourceCorrection no; maxCo 0.3;
    sourceTerms { schemes { U explicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; muc cell; p cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces {}
    injectionModels
    {
        rain1
        {
            type patchInjection; SOI 0; duration 1; parcelBasisType mass; massTotal 2;
            patch rain; parcelsPerSecond 20000; U0 (0 0 -3); flowRateProfile constant 1;
            sizeDistribution
            {
                type RosinRammler;
                RosinRammlerDistribution { minValue 0.0005; maxValue 0.002; lambda 0.001; n 2; }
            }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    stochasticCollisionModel none;
    surfaceFilmModel kinematicSurfaceFilm;
    standardWallInteractionCoeffs { type rebound; }
    kinematicSurfaceFilmCoeffs { interactionType absorb; }
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    { header volScalarField T
      echo 'dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField { ".*" { type fixedValue; value uniform 300; } }'
    } > "$c/0/T"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField { ".*" { type zeroGradient; } }'
    } > "$c/0/p"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    "(rain|sides)" { type noSlip; }
    glass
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
        injectionModels ();
        forces ();
        region film;
        liquidFilmModel kinematicThinFilmIBM;
    }
}
EOF
    } > "$c/0/U"
    { header areaScalarField hf_film
      echo 'dimensions [0 1 0 0 0 0 0]; internalField uniform 5e-05; boundaryField { edges { type zeroGradient; } }'
    } > "$c/0/finite-area/hf_film"
    { header areaVectorField Uf_film
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { edges { type slip; } }'
    } > "$c/0/finite-area/Uf_film"
}

GAS_FIELDS="U p faceType"
FILM_FIELDS="hf_film Uf_film pf_film Ustar"

END_PAR=0.04
decomposeDict() {  # dir
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
        > "$1/system/decomposeParDict"
}

# DarcyWeisbach friction from the area field fdw (after makeFaMesh, which
# gives the face count): 0.03 (1 + 0.5 sin i) for film face i, times $2.
dwfFriction() {  # dir
    sed -i 's/friction ManningStrickler; n 0.005;/friction DarcyWeisbach; DarcyWeisbachField fdw;/' "$1/0/U"
    grep -q "DarcyWeisbachField fdw" "$1/0/U" || { echo "DarcyWeisbachField edit failed"; exit 1; }
}
dwfField() {  # dir [scale]
    local labels
    labels=$(find "$1/constant" -path "*faMesh*" -name faceLabels | head -n 1)
    [ -n "$labels" ] || { echo "no faceLabels under $1/constant"; exit 1; }
    python3 - "$labels" "$1/0/finite-area/fdw" "${2:-1}" <<'PY'
import math, re, sys
txt = open(sys.argv[1]).read()
txt = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
txt = txt[txt.index("}") + 1:]
n = int(re.search(r"(\d+)\s*\(", txt).group(1))
k = float(sys.argv[3])
vals = "\n".join(repr(k * 0.03 * (1 + 0.5 * math.sin(i))) for i in range(n))
with open(sys.argv[2], "w") as f:
    f.write("// OpenFOAM v2606 case (Version: v2606)\n"
            "FoamFile { version 2.0; format ascii; class areaScalarField; object fdw; }\n"
            "dimensions [0 0 0 0 0 0 0];\n"
            f"internalField nonuniform List<scalar> {n}\n(\n{vals}\n);\n"
            "boundaryField { edges { type zeroGradient; } }\n")
PY
}
DWF_FIELDS="hf_film Uf_film pf_film fdw"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    dw=$WORK/of_dwf
    makeCase "$dw"
    dwfFriction "$dw"
    (cd "$dw" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1) ||
        { echo "OpenFOAM v2606 mesh failed (see $dw)"; exit 1; }
    dwfField "$dw"
    (cd "$dw" && kinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM v2606 failed (see $dw)"; exit 1; }
    rm -rf "${REF:?}/dwf"
    for t in $TIMES; do
        mkdir -p "$REF/dwf/$t/finite-area"
        cp "$dw/$t/U" "$dw/$t/p" "$REF/dwf/$t/"
        for f in $DWF_FIELDS; do cp "$dw/$t/finite-area/$f" "$REF/dwf/$t/finite-area/"; done
    done
    if [ "${DWF_ONLY:-}" = 1 ]; then echo "references written to $REF/dwf"; exit 0; fi
    of=$WORK/of
    makeCase "$of"
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        kinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM v2606 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    for t in $TIMES; do
        mkdir -p "$REF/$t/finite-area"
        for f in $GAS_FIELDS; do cp "$of/$t/$f" "$REF/$t/"; done
        for f in $FILM_FIELDS; do cp "$of/$t/finite-area/$f" "$REF/$t/finite-area/"; done
    done
    np=$WORK/of_np2
    makeCase "$np"
    decomposeDict "$np"
    (cd "$np" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 kinematicParcelFoam -parallel > log.run 2>&1) ||
        { echo "OpenFOAM v2606 -parallel failed (see $np)"; exit 1; }
    for r in 0 1; do
        mkdir -p "$REF/np2/processor$r/finite-area"
        for f in $GAS_FIELDS; do cp "$np/processor$r/$END_PAR/$f" "$REF/np2/processor$r/"; done
        for f in $FILM_FIELDS; do cp "$np/processor$r/$END_PAR/finite-area/$f" "$REF/np2/processor$r/finite-area/"; done
    done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" -strict -case . > log.run 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

compareCase() {  # label case-dir
    local label=$1 d=$2 ok=0
    echo "-- $label"
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/$t" "$REF/$t" "$TOL" $GAS_FIELDS || ok=1
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/$t/finite-area" "$REF/$t/finite-area" "$TOL" $FILM_FIELDS || ok=1
    done
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}

fail=0
makeCase "$WORK/case"
if runCase "$WORK/case"; then compareCase "film with two immersed bodies" "$WORK/case" || fail=1; else fail=1; fi

# must-fail controls: file sed-expression label
control() {
    local file=$1 expr=$2 label=$3
    local ctl=$WORK/control
    makeCase "$ctl"
    cp "$ctl/$file" "$ctl/$file.orig"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$ctl/$file.orig"; then
        echo "must-fail control ($label): the perturbation did not apply"; fail=1; return
    fi
    rm -f "${ctl:?}/${file:?}.orig"
    runCase "$ctl" || { fail=1; return; }
    if compareCase "control ($label)" "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required"
    fi
}
control constant/regionFaIBMProperties 's/scale 0.6;/scale 0.61;/' "wiper sine scale 0.6 -> 0.61"
control constant/regionFaIBMProperties 's/stencilRadiusFactor 2;/stencilRadiusFactor 2.1;/' \
    "blade stencilRadiusFactor 2 -> 2.1"

# DarcyWeisbachField.
runDwf() {  # dir [scale]
    local c=$1
    makeCase "$c"
    dwfFriction "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1) ||
        { echo "vela mesh failed in $c"; return 1; }
    dwfField "$c" "${2:-1}"
    (cd "$c" && "$BUILD/vela" -strict -case . > log.run 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
compareDwf() {  # dir
    local d=$1 ok=0 t
    for t in $TIMES; do
        python3 "$FIELDS" "$d/$t" "$REF/dwf/$t" "$TOL" U p || ok=1
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/$t/finite-area" "$REF/dwf/$t/finite-area" "$TOL" $DWF_FIELDS || ok=1
    done
    return $ok
}
echo "-- film friction from a DarcyWeisbachField"
if runDwf "$WORK/dwf"; then
    if compareDwf "$WORK/dwf"; then echo "DarcyWeisbachField: PASS"; else echo "DarcyWeisbachField: FAIL"; fail=1; fi
else
    fail=1
fi
if runDwf "$WORK/dwf_control" 1.01; then
    if compareDwf "$WORK/dwf_control" > "$WORK/dwf_control/compare.log" 2>&1; then
        echo "must-fail control (fdw x 1.01) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control (fdw x 1.01): FAIL as required"
    fi
else
    fail=1
fi

compareDecomposed() {  # label dir
    local label=$1 d=$2 ok=0 r
    echo "-- $label"
    for r in 0 1; do
        local got=$d/processor$r/$END_PAR ref=$REF/np2/processor$r
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$got" "$ref" "$TOL" $GAS_FIELDS | sed "s/^/  processor $r /" || ok=1
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$got/finite-area" "$ref/finite-area" "$TOL" $FILM_FIELDS | sed "s/^/  processor $r /" ||
            ok=1
    done
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}
runDecomposed() {  # dir
    local c=$1
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null) ||
        { echo "vela -parallel failed in $c"; tail -20 "$c/log.run"; return 1; }
}
mkdir -p "$WORK/none"
if ! command -v mpirun > /dev/null; then
    echo "-- 2 processors: SKIPPED (mpirun not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "-- 2 processors: SKIPPED (VelaCFD built without MPI)"
else
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    makeCase "$WORK/np2"
    decomposeDict "$WORK/np2"
    if runDecomposed "$WORK/np2"; then compareDecomposed "2 processors" "$WORK/np2" || fail=1; else fail=1; fi
    ctl=$WORK/np2_control
    makeCase "$ctl"
    decomposeDict "$ctl"
    sed -i 's/stencilRadiusFactor 2;/stencilRadiusFactor 2.1;/' "$ctl/constant/regionFaIBMProperties"
    if runDecomposed "$ctl"; then
        if compareDecomposed "control" "$ctl" > "$ctl/compare.log" 2>&1; then
            cat "$ctl/compare.log"; echo "must-fail control (2 processors, stencilRadiusFactor 2.1) PASSED"; fail=1
        else
            echo "must-fail control (2 processors, blade stencilRadiusFactor 2 -> 2.1): FAIL as required"
        fi
    else
        fail=1
    fi
fi

[ $fail = 0 ] && echo "v2606 immersed-body film validation: PASS" ||
    { echo "v2606 immersed-body film validation: FAIL"; exit 1; }
