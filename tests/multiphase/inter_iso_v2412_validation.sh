#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of interIsoFoam in the OpenFOAM v2412 dialect (the
# geometricVoF library: `reconstructionScheme` isoAlpha, gradAlpha or
# plicRDF, writeFields, the RDF field). OpenFOAM v1912, which CI installs,
# has no reconstructionScheme, so the cases are compared with results that
# OpenFOAM v2412's interIsoFoam computed for the same cases, stored in
# tests/multiphase/data/interIsoV2412/<case> (17 digits).
#
# Cases (2-D, 1 x 1 m closed box, water nu 1e-6 rho 1000, air nu 1.48e-5
# rho 1, sigma 0.07, g = -9.81 y, fixed time steps of 2e-4 s):
#   isoSlosh    32 x 32 cells, a tilted water layer (plane through
#               (0 0.35), normal (0.25 1)) and a drop of radius 0.12 at
#               (0.6 0.7), isoAlpha with writeFields, 20 steps
#   gradSlosh   the same with gradAlpha (PLIC), 20 steps
#   rdfSlosh    the same with plicRDF and writeFields, 20 steps
#   rdfDisc     40 x 40 cells, frozen uniform flow (-0.3 -0.2 0) carrying a
#               disc of radius 0.25 at (0.12 0.2) out through the walls,
#               plicRDF, 40 steps (RDF values on the boundary faces)
#   porousSlosh isoSlosh with interIsoFoam's porosity
#               (constant/porosityProperties, JensenEtAl2014 coefficients)
#               and a porosity field falling from 1 at x = 0 to 0.4 at x = 1
#               (1 - 0.6 x per cell column), 20 steps
#   porousDisc  rdfDisc with that porosity field and porosityProperties
#               without coefficients (frozen flow: only the alpha
#               equation sees the porosity, as discInConstantPorousFlow)
#   porousDiscPar porousDisc on 4 processors (manual decomposition at
#               x = 0.125 and y = 0.2, through the disc): the v2412
#               zoneCPCStencil reaches across the processors, compared
#               after reconstructPar with v2412's own 4-processor run
#   rdfCyclic   32 x 32 cells, cyclic left and right sides, frozen flow
#               (1 0.25 0) carrying a disc of radius 0.2 at (0.75 0.5)
#               across the cyclic pair, plicRDF, 50 steps of 5 ms
#   rdfMoving   rdfSlosh on a mesh rocking about (0.5 0.5 0)
#               (solidBody oscillatingRotatingMotion, 10 degrees, omega
#               20/s), plicRDF, 20 steps of 1 ms
#   rdfRefine   3-D 12 x 12 x 12 box (gravity -z) with a water sphere of
#               radius 0.25 at (0.45 0.5 0.6) on a dynamicRefineFvMesh
#               (one level around 0.001 < alpha < 0.999, every step),
#               plicRDF, 20 steps of 1 ms: interIsoFoam reconstructs before
#               each mesh update and rebuilds alpha from the mapped planes
# alpha.water, U, p_rgh, interfaceNormal/interfaceCentre and RDF must agree
# within 1e-8 of their largest reference value; they agree to ~1e-12.
# Must-fail controls: rdfCyclic with the flow speed changed by 1%,
# rdfMoving with omega changed by 1%, rdfRefine with g changed by 1%,
# rdfSlosh with the water viscosity changed by 1%,
# rdfDisc with plicRDF limited to 1 iteration (also porousDiscPar), and
# porousSlosh with the
# added-mass coefficient gamma_p changed by 1%, must FAIL against the
# references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/inter_iso_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "inter_iso_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_iso_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/interIsoV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_IIV_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir kind(slosh|disc) reconstructionScheme writeFields endTime [porous]
makeCase() {
    local c=$1 kind=$2 scheme=$3 wf=$4 tEnd=$5
    mkdir -p "$c/0" "$c/constant" "$c/system"
    local n=32 frozen=no U0="(0 0 0)" Ubc="noSlip"
    if [ "$kind" = disc ]; then n=40 frozen=yes U0="(-0.3 -0.2 0)" Ubc="zeroGradient"; fi
    { header dictionary blockMeshDict
      cat <<EOF
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.02) (1 0 0.02) (1 1 0.02) (0 1 0.02));
blocks (hex (0 1 2 3 4 5 6 7) ($n $n 1) simpleGrading (1 1 1));
patches (
    wall walls ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0))
    empty frontAndBack ((0 3 2 1) (4 5 6 7))
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application interIsoFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime $tEnd; deltaT 0.0002;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { div(rhoPhi,U) Gauss linearUpwind grad(U); div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.water.*"
    {
        reconstructionScheme $scheme;
        writeFields $wf;
        isoFaceTol 1e-8;
        surfCellTol 1e-8;
        nAlphaBounds 3;
        snapTol 1e-12;
        clip true;
        nAlphaSubCycles 1;
        cAlpha 1;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    frozenFlow $frozen;
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 3;
    nNonOrthogonalCorrectors 0;
    pRefCell 0;
    pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    if [ "$kind" = disc ]; then
        { header dictionary setAlphaFieldDict
          echo "field alpha.water; type cylinder; radius 0.25; direction (0 0 1); origin (0.12 0.2 0);"
        } > "$c/system/setAlphaFieldDict"
    else
        { header dictionary setAlphaFieldDict
          echo "field alpha.water; type plane; origin (0 0.35 0); direction (0.25 1 0);"
        } > "$c/system/setAlphaFieldDict"
        { header dictionary setAlphaFieldDict.drop
          echo "field alpha.water; type cylinder; radius 0.12; direction (0 0 1); origin (0.6 0.7 0);"
        } > "$c/system/setAlphaFieldDict.drop"
    fi
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform $U0;"
      echo "boundaryField { walls { type $Ubc; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField alpha.water
      echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }"
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type fixedFluxPressure; value uniform 0; } frontAndBack { type empty; } }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type calculated; value uniform 0; } frontAndBack { type empty; } }"
    } > "$c/0/p"
    { header dictionary transportProperties
      cat <<'EOF'
phases (water air);
water { transportModel Newtonian; nu 1e-06; rho 1000; }
air { transportModel Newtonian; nu 1.48e-05; rho 1; }
sigma 0.07;
EOF
    } > "$c/constant/transportProperties"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary turbulenceProperties
      echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    if [ "${6:-}" = porous ] || [ "${6:-}" = porousFrozen ]; then
        { header dictionary porosityProperties
          echo "porosityEnabled true;"
          if [ "$6" = porous ]; then
              echo "JensenEtAl2014Coeffs { alpha 500; beta 2; gamma_p 0.34; d50 0.0159; KC 128; }"
          fi
        } > "$c/constant/porosityProperties"
        { header volScalarField porosity
          echo "dimensions [0 0 0 0 0 0 0];"
          echo "internalField nonuniform List<scalar> $((n * n)) ("
          awk -v n="$n" 'BEGIN { for (j = 0; j < n; ++j) for (i = 0; i < n; ++i) printf "%.17g\n", 1 - 0.6 * (i + 0.5) / n }'
          echo ");"
          echo "boundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }"
        } > "$c/0/porosity"
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" setAlphaField > log.setAlphaField 2>&1 &&
        { [ "$kind" = disc ] || { mv system/setAlphaFieldDict system/setAlphaFieldDict.layer &&
            mv system/setAlphaFieldDict.drop system/setAlphaFieldDict &&
            "$BUILD/vela" setAlphaField > log.setAlphaField.drop 2>&1; }; }) ||
        { echo "$c: case generation failed"; exit 1; }
}

# makeExtra dir kind(cyclic|moving|refine): the cyclic, moving and
# refining cases (plicRDF).
makeExtra() {
    local c=$1 kind=$2
    if [ "$kind" = moving ]; then
        makeCase "$c" slosh plicRDF false 0.02
        sed -i 's/deltaT 0.0002;/deltaT 0.001;/' "$c/system/controlDict"
        { header dictionary dynamicMeshDict
          cat <<'EOF'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction oscillatingRotatingMotion;
origin (0.5 0.5 0);
amplitude (0 0 10);
omega 20;
EOF
        } > "$c/constant/dynamicMeshDict"
        sed -i 's/type noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$c/0/U"
        return
    fi
    local n=32 nz=1 lz=0.02 U0="(1 0.25 0)" frozen=yes dt=0.005 tEnd=0.25 g="(0 -9.81 0)"
    local sides="left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((2 6 5 1)); }
    walls { type wall; faces ((3 7 6 2) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }"
    if [ "$kind" = refine ]; then
        n=12 nz=12 lz=1 U0="(0 0 0)" frozen=no dt=0.001 tEnd=0.02 g="(0 0 -9.81)"
        sides="walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }"
    fi
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 $lz) (1 0 $lz) (1 1 $lz) (0 1 $lz));
blocks (hex (0 1 2 3 4 5 6 7) ($n $n $nz) simpleGrading (1 1 1));
boundary (
    $sides
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application interIsoFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime $tEnd; deltaT $dt;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    cp "$WORK/rdfSlosh/system/fvSchemes" "$c/system/"
    sed -e "s/frozenFlow no;/frozenFlow $frozen;/" "$WORK/rdfSlosh/system/fvSolution" > "$c/system/fvSolution"
    sed -i 's/writeFields true;/writeFields false;/' "$c/system/fvSolution"
    cp "$WORK/rdfSlosh/constant/transportProperties" "$WORK/rdfSlosh/constant/turbulenceProperties" "$c/constant/"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value $g;"
    } > "$c/constant/g"
    local Ubc="walls { type zeroGradient; }" pbc="walls { type fixedFluxPressure; value uniform 0; }"
    local abc="walls { type zeroGradient; }" cbc="walls { type calculated; value uniform 0; }" emp=""
    if [ "$kind" = cyclic ]; then
        emp=" left { type cyclic; } right { type cyclic; } frontAndBack { type empty; }"
        { header dictionary setAlphaFieldDict
          echo "field alpha.water; type cylinder; radius 0.2; direction (0 0 1); origin (0.75 0.5 0);"
        } > "$c/system/setAlphaFieldDict"
    else
        Ubc="walls { type noSlip; }"
        { header dictionary setAlphaFieldDict
          echo "field alpha.water; type sphere; radius 0.25; origin (0.45 0.5 0.6);"
        } > "$c/system/setAlphaFieldDict"
        { header dictionary dynamicMeshDict
          cat <<'EOF'
dynamicFvMesh dynamicRefineFvMesh;
refineInterval 1;
field alpha.water;
lowerRefineLevel 0.001;
upperRefineLevel 0.999;
unrefineLevel 10;
nBufferLayers 1;
maxRefinement 1;
maxCells 1000000;
correctFluxes ((phi none) (nHatf none) (rhoPhi none) (alphaPhi_ none) (ghf none) (phi0 none) (dVf_ none));
dumpLevel true;
EOF
        } > "$c/constant/dynamicMeshDict"
        sed -i 's/pRefCell 0;/pRefCell 0; correctPhi yes;/' "$c/system/fvSolution"
    fi
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform $U0;"
      echo "boundaryField { $Ubc$emp }"
    } > "$c/0/U"
    { header volScalarField alpha.water
      echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { $abc$emp }"
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { $pbc$emp }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { $cbc$emp }"
    } > "$c/0/p"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setAlphaField > log.setAlphaField 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

# name kind scheme writeFields endTime
cases=(
    "isoSlosh slosh isoAlpha true 0.004"
    "gradSlosh slosh gradAlpha false 0.004"
    "rdfSlosh slosh plicRDF true 0.004"
    "rdfDisc disc plicRDF false 0.008"
    "porousSlosh slosh isoAlpha false 0.004 porous"
    "porousDisc disc plicRDF false 0.008 porousFrozen"
)
# name kind endTime (plicRDF, made after the cases above)
extras=(
    "rdfCyclic cyclic 0.25"
    "rdfMoving moving 0.02"
    "rdfRefine refine 0.02"
)
for entry in "${cases[@]}"; do
    read -r name kind scheme wf tEnd porous <<<"$entry"
    rm -rf "${WORK:?}/$name"
    makeCase "$WORK/$name" "$kind" "$scheme" "$wf" "$tEnd" "$porous"
done
for entry in "${extras[@]}"; do
    read -r name kind tEnd <<<"$entry"
    rm -rf "${WORK:?}/$name"
    makeExtra "$WORK/$name" "$kind"
    cases+=("$name $kind plicRDF false $tEnd")
done

# porousDiscPar: porousDisc decomposed into 4 by cell columns and rows.
makePar() {  # source-case dir
    local c=$2
    rm -rf "${c:?}"; mkdir -p "$c"
    cp -r "$1/0" "$1/constant" "$1/system" "$c/"
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 4; method manual; coeffs { dataFile "cellDecomposition"; }'
    } > "$c/system/decomposeParDict"
    { header labelList cellDecomposition
      echo 1600; echo "("
      for j in $(seq 0 39); do for i in $(seq 0 39); do
          echo $(( (i >= 5 ? 1 : 0) + (j >= 8 ? 2 : 0) ))
      done; done
      echo ")"
    } > "$c/constant/cellDecomposition"
}
makePar "$WORK/porousDisc" "$WORK/porousDiscPar"
# isoSloshPar: isoSlosh on 4 processors (simple 2 x 2), against isoSlosh's
# serial reference: the interface crosses the processor patches, and the
# bounding passes must stop on every processor together (v2412's gMax/gMin).
rm -rf "${WORK:?}/isoSloshPar"; mkdir -p "$WORK/isoSloshPar"
cp -r "$WORK/isoSlosh/0" "$WORK/isoSlosh/constant" "$WORK/isoSlosh/system" "$WORK/isoSloshPar/"
{ header dictionary decomposeParDict
  echo 'numberOfSubdomains 4; method simple; coeffs { n (2 2 1); }'
} > "$WORK/isoSloshPar/system/decomposeParDict"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}

fieldsOf() {  # scheme writeFields
    local f="alpha.water U p_rgh"
    [ "$2" = true ] && f="$f interfaceNormal.water interfaceCentre.water"
    [ "$1" = plicRDF ] && f="$f RDF"
    echo "$f"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interIsoFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"
    for entry in "${cases[@]}"; do
        read -r name kind scheme wf tEnd _ <<<"$entry"
        of="$WORK/${name}_v2412"
        rm -rf "${of:?}"; cp -r "$WORK/$name" "$of"
        (cd "$of" && interIsoFoam > log.interIsoFoam 2>&1)
        mkdir -p "$REF/$name"
        for f in $(fieldsOf "$scheme" "$wf"); do cp "$of/$tEnd/$f" "$REF/$name/"; done
    done
    of="$WORK/porousDiscPar_v2412"
    rm -rf "${of:?}"; cp -r "$WORK/porousDiscPar" "$of"
    (cd "$of" && decomposePar > log.decomposePar 2>&1 && $MPIRUN -np 4 interIsoFoam -parallel > log.interIsoFoam 2>&1 &&
        reconstructPar -latestTime > log.reconstructPar 2>&1)
    mkdir -p "$REF/porousDiscPar"
    for f in $(fieldsOf plicRDF false); do cp "$of/0.008/$f" "$REF/porousDiscPar/"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
vela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (interIsoFoam)" "$1/log.vela" || { echo "$1: vela did not run interIsoFoam"; return 1; }
}
compare() {  # label time-dir ref-dir fields...
    local label=$1 dir=$2 ref=$3
    shift 3
    echo "-- $label"
    if python3 "$FIELDS" "$dir" "$ref" "$TOL" "$@"; then
        echo "$label: PASS"
    else
        echo "$label: FAIL"; return 1
    fi
}

for entry in "${cases[@]}"; do
    read -r name kind scheme wf tEnd _ <<<"$entry"
    vela "$WORK/$name" || { fail=1; continue; }
    # shellcheck disable=SC2046
    compare "$name" "$WORK/$name/$tEnd" "$REF/$name" $(fieldsOf "$scheme" "$wf") || fail=1
done

velaPar() {  # case-dir
    (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "$1: decomposed vela failed"; tail -20 "$1/log.vela"; return 1; }
}
# shellcheck disable=SC2046
if velaPar "$WORK/porousDiscPar"; then
    compare porousDiscPar "$WORK/porousDiscPar/0.008" "$REF/porousDiscPar" $(fieldsOf plicRDF false) || fail=1
else
    fail=1
fi
# shellcheck disable=SC2046
# (A hang, the passes disagreeing between processors, ends at the timeout.)
if (cd "$WORK/isoSloshPar" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    timeout 600 $MPIRUN -np 4 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
    "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1); then
    compare isoSloshPar "$WORK/isoSloshPar/0.004" "$REF/isoSlosh" $(fieldsOf isoAlpha true) || fail=1
else
    echo "isoSloshPar: decomposed vela failed or hung"; fail=1
fi
ctl=$WORK/porousDiscPar_control
makePar "$WORK/porousDisc" "$ctl"
sed -i 's/clip true;/clip true; iterations 1;/' "$ctl/system/fvSolution"
# shellcheck disable=SC2046
if velaPar "$ctl" && ! compare "control (porousDiscPar 1 iteration)" "$ctl/0.008" "$REF/porousDiscPar" \
    $(fieldsOf plicRDF false) > "$ctl/compare.log" 2>&1; then
    echo "must-fail control (porousDiscPar 1 iteration): FAIL as required"
else
    cat "$ctl/compare.log" 2>/dev/null; echo "must-fail control (porousDiscPar 1 iteration) did not fail"; fail=1
fi

# must-fail controls: name sed-expression file label
control() {
    local name=$1 expr=$2 file=$3 label=$4 tEnd=$5 scheme=$6 wf=$7
    local ctl=$WORK/${name}_control
    rm -rf "${ctl:?}"; mkdir -p "$ctl"
    cp -r "$WORK/$name/constant" "$WORK/$name/system" "$WORK/$name/0" "$ctl/"
    cp "$ctl/$file" "$ctl/$file.orig"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$ctl/$file.orig"; then
        echo "must-fail control ($label): the perturbation did not apply"; fail=1; return
    fi
    rm -f "$ctl/$file.orig"
    vela "$ctl" || { fail=1; return; }
    # shellcheck disable=SC2046
    if compare "control ($label)" "$ctl/$tEnd" "$REF/$name" $(fieldsOf "$scheme" "$wf") > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required"
    fi
}
control rdfCyclic 's/(1 0.25 0)/(1.01 0.2525 0)/' 0/U "flow speed x 1.01" 0.25 plicRDF false
control rdfMoving 's/omega 20;/omega 20.2;/' constant/dynamicMeshDict "omega x 1.01" 0.02 plicRDF false
control rdfRefine 's/(0 0 -9.81)/(0 0 -9.9081)/' constant/g "g x 1.01" 0.02 plicRDF false
control rdfSlosh 's/nu 1e-06; rho 1000;/nu 1.01e-06; rho 1000;/' constant/transportProperties "water nu x 1.01" \
    0.004 plicRDF true
control rdfDisc 's/clip true;/clip true; iterations 1;/' system/fvSolution "plicRDF 1 iteration" 0.008 plicRDF false
control porousSlosh 's/gamma_p 0.34;/gamma_p 0.3434;/' constant/porosityProperties "gamma_p x 1.01" \
    0.004 isoAlpha false
control porousDisc 's/porosityEnabled true;/porosityEnabled false;/' constant/porosityProperties "porosity off" \
    0.008 isoAlpha false

# The isoAdvector step on the device (static serial meshes) gives the host
# version's results exactly: isoSlosh again with VELA_ISO_HOST=1.
hostRun=$WORK/isoSlosh_host
rm -rf "${hostRun:?}"; mkdir -p "$hostRun"
cp -r "$WORK/isoSlosh/constant" "$WORK/isoSlosh/system" "$WORK/isoSlosh/0" "$hostRun/"
if (cd "$hostRun" && VELA_ISO_HOST=1 "$BUILD/vela" -strict > log.vela 2>&1); then
    if diff -r "$WORK/isoSlosh/0.004" "$hostRun/0.004" > /dev/null; then
        echo "isoSlosh device step = host step: PASS"
    else
        echo "isoSlosh device step = host step: FAIL"; diff -rq "$WORK/isoSlosh/0.004" "$hostRun/0.004"; fail=1
    fi
else
    echo "isoSlosh (VELA_ISO_HOST=1): vela failed"; tail -20 "$hostRun/log.vela"; fail=1
fi

[ $fail = 0 ] && echo "interIsoFoam (v2412) validation: PASS" || { echo "interIsoFoam (v2412) validation: FAIL"; exit 1; }
