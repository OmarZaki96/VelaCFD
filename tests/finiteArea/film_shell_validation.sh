#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's velocityFilmShell condition: pimpleFoam
# gas flow over a wall carrying a thin liquid film (kinematicThinFilm on the
# finite-area mesh of the wall, evolved once per time step from the gas wall
# shear, its surface velocity fed back to the gas). OpenFOAM v1912, which CI
# installs, has neither, so the results are compared with what OpenFOAM v2412
# computed for the same cases, stored in tests/finiteArea/data/filmShell/<case>
# (17 digits).
#
# Both cases: a box 0.05 x 0.1 x 0.02 m (10 x 20 x 4 cells, its top sheared in
# x so the film faces are parallelograms), gas inlet at y = 0, outlet at
# y = 0.1, the film on the wall z = 0 under an inclined gravity, made with
# vela blockMesh and vela makeFaMesh (v2412 layout: system/finite-area,
# constant/finite-area). The film thickness starts patchy (wet and dry faces)
# so the contact-angle force acts on many edges; h comes in at the inlet and
# leaves through an inletOutlet outlet (v2412's neg(phi) rule).
#   manning    ManningStrickler wall friction, gas friction Cf 0.9,
#              dynamicContactAngle Ttheta constant 45 + a normal
#              distribution (OpenFOAM's Random(0) sequence), Gamma 0.5 h and
#              linearUpwind Uf convection, corrected lnGrad
#   quadratic  quadraticProfile wall friction, Cf 0.2, dynamicContactAngle
#              Utheta table, deltaWet 5e-5, upwind convection,
#              limited 0.33 lnGrad/laplacian
# 10 time steps; U, p and the film fields hf, Uf, pf, phif, phi2s and the
# contact force must agree within 1e-8 of their largest reference value
# (they agree to ~1e-13).
# Must-fail controls: manning with Cf 0.909 and quadratic with Ccf 0.404
# must FAIL against the references.
#
# Decomposed: manning with the whole box sheared in x along y (the film faces
# parallelograms, so v2412's non-orthogonal processor-edge geometry counts),
# split in two along x (the film across the cut, a contact line on it), vela
# decomposePar and the solver on 2 processors; each
# processor's fields are compared with OpenFOAM v2412's own 2-processor run
# (data/filmShell/manningP; OpenFOAM's serial and 2-processor results differ
# by ~10%: v2412 applies no contact force on processor edges and draws the
# contact-angle perturbation per processor). Must-fail control: Cf 0.909.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/finiteArea/film_shell_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "film_shell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_shell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/filmShell"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-8}
END=0.01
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
    (0 0 0) (0.05 0 0) (0.05 0.1 0) (0 0.1 0)
    (0.01 0 0.02) (0.06 0 0.02) (0.06 0.1 0.02) (0.01 0.1 0.02)
);
blocks ( hex (0 1 2 3 4 5 6 7) (10 20 4) simpleGrading (1 1 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 1 5 4)); }
    outlet { type patch; faces ((3 7 6 2)); }
    side { type patch; faces ((0 4 7 3) (1 2 6 5)); }
    top { type patch; faces ((4 5 6 7)); }
    film { type wall; faces ((0 3 2 1)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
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
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary faMeshDefinition
      cat <<'EOF'
polyMeshPatches ( film );
boundary
{
    inlet { type patch; neighbourPolyPatch inlet; }
    outlet { type patch; neighbourPolyPatch outlet; }
    side { type patch; neighbourPolyPatch side; }
}
EOF
    } > "$c/system/finite-area/faMeshDefinition"
    local hdiv=Gamma udiv=linearUpwind lngrad=corrected
    [ "$v" = quadratic ] && { hdiv=upwind; udiv=upwind; lngrad="limited 0.33"; }
    [ "$hdiv" = Gamma ] && hdiv="Gamma 0.5"
    { header dictionary faSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phif_film,hf_film) Gauss $hdiv;
    div(phi2s_film,Uf_film) Gauss $udiv;
}
laplacianSchemes { default none; laplacian(hf_film) Gauss linear $lngrad; }
interpolationSchemes { default linear; }
lnGradSchemes { default $lngrad; }
fluxRequired { hf_film true; }
EOF
    } > "$c/system/finite-area/faSchemes"
    { header dictionary faSolution
      cat <<'EOF'
solvers
{
    Uf_film { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
    hf_film { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor true; nOuterCorr 3; nCorr 1; nNonOrthCorr 0; nFilmCorr 1; }
EOF
    } > "$c/system/finite-area/faSolution"
    { header uniformDimensionedVectorField g
      echo 'dimensions [0 1 -2 0 0 0 0]; value (0.8 1.7 -9.6);'
    } > "$c/constant/g"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1.5e-05;'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } \
        > "$c/constant/turbulenceProperties"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    side { type zeroGradient; }
    top { type zeroGradient; }
    film { type zeroGradient; }
}
EOF
    } > "$c/0/p"
    local model
    if [ "$v" = manning ]; then
        model='
        laminarCoeffs { shearStress simple; friction ManningStrickler; n 0.1; Cf 0.9; }
        injectionModels ();
        forces (dynamicContactAngle);
        dynamicContactAngleCoeffs
        {
            Ccf 0.085;
            Ttheta constant 45;
            distribution
            {
                type normal;
                normalDistribution { minValue 50; maxValue 100; mu 75; sigma 100; }
            }
        }'
    else
        model='
        deltaWet 5e-5;
        laminarCoeffs { shearStress simple; friction quadraticProfile; Cf 0.2; }
        injectionModels ();
        forces (dynamicContactAngle);
        dynamicContactAngleCoeffs
        {
            Ccf 0.4;
            Utheta table ((0 30) (0.05 60) (1 90));
            distribution
            {
                type normal;
                normalDistribution { minValue 0; maxValue 20; mu 10; sigma 5; }
            }
        }'
    fi
    { header volVectorField U
      cat <<EOF
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0.3 0);
boundaryField
{
    inlet { type fixedValue; value uniform (0 0.3 0); }
    outlet { type zeroGradient; }
    side { type slip; }
    top { type slip; }
    film
    {
        type velocityFilmShell;
        active true;
        U U;
        pRef 1e5;
        T0 300;
        thermo { H2O; }
        turbulence laminar;$model
        region film;
        liquidFilmModel kinematicThinFilm;
        value uniform (0 0 0);
    }
}
EOF
    } > "$c/0/U"
    # Patchy start: every face index i with (7919 i) mod 11 < 4 wet.
    local hvals
    hvals=$(awk 'BEGIN { for (i = 0; i < 200; ++i) print ((i * 7919) % 11 < 4 ? "0.0002" : "1e-05") }')
    { header areaScalarField hf_film
      cat <<EOF
dimensions [0 1 0 0 0 0 0];
internalField nonuniform List<scalar> 200
(
$hvals
);
boundaryField
{
    inlet { type fixedValue; value uniform 0.00015; }
    outlet { type inletOutlet; phi phi2s_film; inletValue uniform 1e-05; value uniform 1e-05; }
    side { type zeroGradient; }
}
EOF
    } > "$c/0/finite-area/hf_film"
    { header areaVectorField Uf_film
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (0 0.02 0); }
    outlet { type zeroGradient; }
    side { type slip; }
}
EOF
    } > "$c/0/finite-area/Uf_film"
}

FILM_FIELDS="hf_film Uf_film pf_film phif_film phi2s_film contactAngle:contactForce"
GAS_FIELDS="U p"
CASES="manning quadratic"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for name in $CASES; do
        of=$WORK/${name}_of
        makeCase "$of" "$name"
        (cd "$of" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
            pimpleFoam > log.run 2>&1) || { echo "$name: OpenFOAM v2412 failed (see $of)"; exit 1; }
        rm -rf "${REF:?}/$name"
        mkdir -p "$REF/$name/finite-area"
        for f in $GAS_FIELDS; do cp "$of/$END/$f" "$REF/$name/"; done
        for f in $FILM_FIELDS; do cp "$of/$END/finite-area/$f" "$REF/$name/finite-area/"; done
    done
    echo "references written to $REF"
    exit 0
fi

# runCase dir [vela options]: mesh, finite-area mesh and run with Vela.
runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" -case . "$@" > log.run 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

compareCase() {  # label case-dir name
    local label=$1 d=$2 name=$3 ok=0
    echo "-- $label"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END" "$REF/$name" "$TOL" $GAS_FIELDS || ok=1
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END/finite-area" "$REF/$name/finite-area" "$TOL" $FILM_FIELDS || ok=1
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}

fail=0
for name in $CASES; do
    makeCase "$WORK/$name" "$name"
    runCase "$WORK/$name" -strict || { fail=1; continue; }
    compareCase "$name" "$WORK/$name" "$name" || fail=1
done

# must-fail controls: name sed-expression-on-0/U label
control() {
    local name=$1 expr=$2 label=$3
    local ctl=$WORK/${name}_control
    makeCase "$ctl" "$name"
    cp "$ctl/0/U" "$ctl/0/U.orig"
    sed -i "$expr" "$ctl/0/U"
    if cmp -s "$ctl/0/U" "$ctl/0/U.orig"; then
        echo "must-fail control ($label): the perturbation did not apply"; fail=1; return
    fi
    rm -f "$ctl/0/U.orig"
    runCase "$ctl" || { fail=1; return; }
    if compareCase "control ($label)" "$ctl" "$name" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required"
    fi
}
control manning 's/ Cf 0.9; / Cf 0.909; /' "gas friction Cf 0.9 -> 0.909"
control quadratic 's/Ccf 0.4;/Ccf 0.404;/' "contact angle Ccf 0.4 -> 0.404"

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# runDecomposed dir: 2 processors (simple 2 1 1), OpenFOAM v2412's banner so
# vela decomposePar takes the v2412 finite-area layout
runDecomposed() {
    local c=$1
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
        > "$c/system/decomposeParDict"
    sed -i '1i /* Version: v2412 */' "$c/system/controlDict"
    sed -i 's/(0.05 0.1 0) (0 0.1 0)/(0.07 0.1 0) (0.02 0.1 0)/; s/(0.06 0.1 0.02) (0.01 0.1 0.02)/(0.08 0.1 0.02) (0.03 0.1 0.02)/' \
        "$c/system/blockMeshDict"
    grep -q '(0.07 0.1 0)' "$c/system/blockMeshDict" || { echo "the shear did not apply"; return 1; }
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null) ||
        { echo "vela failed in $c"; tail -20 "$c"/log.*; return 1; }
}
compareDecomposed() {  # label case-dir
    local label=$1 d=$2 ok=0 p
    echo "-- $label"
    for p in 0 1; do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/processor$p/$END" "$REF/manningP/processor$p" "$TOL" $GAS_FIELDS || ok=1
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/processor$p/$END/finite-area" "$REF/manningP/processor$p/finite-area" "$TOL" \
            $FILM_FIELDS || ok=1
    done
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}
makeCase "$WORK/manningP" manning
if runDecomposed "$WORK/manningP"; then
    compareDecomposed "manning on 2 processors" "$WORK/manningP" || fail=1
else
    fail=1
fi
ctl=$WORK/manningP_control
makeCase "$ctl" manning
sed -i 's/ Cf 0.9; / Cf 0.909; /' "$ctl/0/U"
if ! runDecomposed "$ctl"; then
    fail=1
elif compareDecomposed "decomposed control" "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"; echo "must-fail control (decomposed, Cf 0.909) PASSED: the comparison cannot see it"; fail=1
else
    echo "must-fail control (decomposed, Cf 0.909): FAIL as required"
fi

[ $fail = 0 ] && echo "velocityFilmShell (v2412 kinematicThinFilm) validation: PASS" ||
    { echo "velocityFilmShell (v2412 kinematicThinFilm) validation: FAIL"; exit 1; }
