#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's atmosphericModels library, which
# OpenFOAM v1912, which CI installs, does not have: the atmCoriolisUSource,
# atmAmbientTurbSource, atmBuoyancyTurbSource, atmLengthScaleTurbSource and
# atmPlantCanopy{U,T,Turb}Source options (kEpsilon and kOmegaSST), the
# atmEpsilonWallFunction, atmOmegaWallFunction, atmNutkWallFunction and
# atmAlphatkWallFunction wall functions, the atmTurbulentHeatFluxTemperature
# ground condition, the kL turbulence model, the ObukhovLength function
# object and the v2412 directionalMeshWave wall distance; with the exact
# cellMDLimited gradient of grad(U) and a calculated alphat patch under a
# temperature jump (alphat = nut/Prt there). The results are compared with
# what OpenFOAM v2412 computed for the same cases, stored in
# tests/solvers/data/v2412AtmosphericModels (17 digits).
#
# The cases: buoyantBoussinesqSimpleFoam in a periodic 40 x 40 x 600 m
# column (3 x 3 x 24 cells graded towards the ground) driven by a pressure
# gradient, with a canopy (LAD) in the lowest 20 m, a heated ground and an
# initial temperature profile with stable and unstable layers, 10 SIMPLE
# iterations; kEpsilon, kOmegaSST and kL. Fields within 1e-9 of their
# largest reference value. ObukhovLength's Ustar is not compared: in the
# upper layers grad(U) is round-off (1e-15), and Ustar = sqrt(nut |S|)
# turns that into 1e-7 differences (ObukhovLength itself is compared).
# Must-fail control: the kEpsilon case with the Coriolis Omega 5% larger
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_atmospheric_models_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_atmospheric_models_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_atmospheric_models_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412AtmosphericModels"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_ATM_TOL:-1e-9}
END=10
NZ=24
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# A cell field from a function of the layer mid-height z (blockMesh numbers
# the cells x fastest, then y, then z; 9 cells a layer).
layered() {  # expression-in-z
    python3 - "$1" "$NZ" <<'PY'
import math, sys
expr, nz = sys.argv[1], int(sys.argv[2])
r = 10.0 ** (1.0 / (nz - 1))
dz0 = 600.0 * (r - 1) / (r ** nz - 1)
zs, z = [], 0.0
for k in range(nz):
    dz = dz0 * r ** k
    zs.append(z + dz / 2)
    z += dz
vals = []
for zc in zs:
    v = eval(expr, {"math": math, "z": zc})
    vals += ["%.12g" % v] * 9
print("nonuniform List<scalar> %d\n(\n%s\n)" % (len(vals), "\n".join(vals)))
PY
}

sides() { printf '    "(inlet|outlet|left|right)" { type cyclic; }\n'; }

field() {  # dir class name dims internal bottom top
    { header "$2" "$3"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n    bottom { %s }\n    top { %s }\n' "$4" "$5" "$6" "$7"
      sides
      echo "}"
    } > "$1/0/$3"
}

makeCase() {  # dir model(kEpsilon|kOmegaSST|kL) OmegaZ
    local c=$1 model=$2 om=$3
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
vertices ( (0 0 0) (40 0 0) (40 40 0) (0 40 0) (0 0 600) (40 0 600) (40 40 600) (0 40 600) );
blocks ( hex (0 1 2 3 4 5 6 7) (3 3 $NZ) simpleGrading (1 1 10) );
edges ();
boundary
(
    bottom { type wall; faces ((0 3 2 1)); }
    top { type patch; faces ((4 5 6 7)); }
    inlet { type cyclic; neighbourPatch outlet; faces ((0 4 7 3)); }
    outlet { type cyclic; neighbourPatch inlet; faces ((1 2 6 5)); }
    left { type cyclic; neighbourPatch right; faces ((0 1 5 4)); }
    right { type cyclic; neighbourPatch left; faces ((3 7 6 2)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application buoyantBoussinesqSimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
EOF
      if [ "$model" = kOmegaSST ]; then
          echo "functions { ObukhovLength1 { type ObukhovLength; libs (atmosphericModels); U U; writeControl writeTime; } }"
      fi
    } > "$c/system/controlDict"
    local wd="method meshWave;"
    [ "$model" = kOmegaSST ] && wd="method directionalMeshWave; normal (0 0 1);"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellMDLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,T) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { $wd }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 3000; }
    "(U|T|k|epsilon|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 3000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    fields { p_rgh 0.3; }
    equations { U 0.5; T 0.3; "(k|epsilon|omega)" 0.5; }
}
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);"; } > "$c/constant/g"
    { header dictionary transportProperties
      echo "transportModel Newtonian; nu 1.5e-05; beta 3e-03; TRef 300; Pr 0.9; Prt 0.7;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      case $model in
          kEpsilon) echo "simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs off;
              kEpsilonCoeffs { Cmu 0.09; C1 1.44; C2 1.92; C3 0; sigmak 1; sigmaEps 1.3; } }" ;;
          kOmegaSST) echo "simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off;
              kOmegaSSTCoeffs { C1 1.44; C2 1.92; } }" ;;
          kL) echo "simulationType RAS; RAS { RASModel kL; turbulence on; printCoeffs off;
              kLCoeffs { CbStable 0.25; CbUnstable 0.35; Lmax 41; } }" ;;
      esac
    } > "$c/constant/turbulenceProperties"
    { header dictionary fvOptions
      cat <<EOF
pressureGradient
{
    type vectorSemiImplicitSource; volumeMode specific; selectionMode all;
    sources { U ((0 2e-03 0) 0); }
}
coriolis { type atmCoriolisUSource; selectionMode all; Omega (0 0 $om); }
canopyU { type atmPlantCanopyUSource; selectionMode all; }
canopyT { type atmPlantCanopyTSource; selectionMode all; }
EOF
      if [ "$model" != kL ]; then
          cat <<'EOF'
ambient { type atmAmbientTurbSource; selectionMode all; kAmb 1e-04; epsilonAmb 7.2e-08; omegaAmb 8e-04; }
buoyancy { type atmBuoyancyTurbSource; selectionMode all; rho rho; Lmax 200; beta 3.3e-03; }
lengthScale { type atmLengthScaleTurbSource; selectionMode all; Lmax 200; n 3; }
canopyTurb { type atmPlantCanopyTurbSource; selectionMode all; rho rho; }
EOF
      fi
    } > "$c/constant/fvOptions"
    field "$c" volVectorField U "[0 1 -1 0 0 0 0]" "uniform (8 1 0)" \
        "type fixedValue; value uniform (0 0 0);" "type slip;"
    field "$c" volScalarField p_rgh "[0 2 -2 0 0 0 0]" "uniform 0" \
        "type fixedFluxPressure; rho rhok; value uniform 0;" "type fixedFluxPressure; rho rhok; value uniform 0;"
    field "$c" volScalarField T "[0 0 0 1 0 0 0]" \
        "$(layered '300 + 0.003*z + 0.6*math.sin(z/70)')" \
        "type atmTurbulentHeatFluxTemperature; heatSource flux; alphaEff alphaEff; Cp0 1005; q uniform 0.02; value uniform 300;" \
        "type fixedValue; value uniform 299;"
    field "$c" volScalarField k "[0 2 -2 0 0 0 0]" "uniform 0.8" \
        "type kqRWallFunction; value uniform 0.8;" "type slip;"
    field "$c" volScalarField nut "[0 2 -1 0 0 0 0]" "uniform 0" \
        "type atmNutkWallFunction; kappa 0.4; Cmu 0.09; z0 uniform 0.1; value uniform 0;" "type calculated; value uniform 0;"
    field "$c" volScalarField alphat "[0 2 -1 0 0 0 0]" "uniform 0" \
        "type atmAlphatkWallFunction; Cmu 0.09; kappa 0.4; Pr 0.9; Prt uniform 0.74; z0 uniform 0.1; value uniform 0;" \
        "type calculated; value uniform 0;"
    field "$c" volScalarField Cd "[0 0 0 0 0 0 0]" "uniform 0.2" \
        "type fixedValue; value uniform 0;" "type fixedValue; value uniform 0;"
    field "$c" volScalarField LAD "[0 -1 0 0 0 0 0]" "$(layered '0.14 if z < 20 else 0')" \
        "type fixedValue; value uniform 0.14;" "type fixedValue; value uniform 0;"
    field "$c" volScalarField qPlant "[0 2 -3 0 0 0 0]" "$(layered '40 if z < 20 else 0')" \
        "type fixedValue; value uniform 0;" "type fixedValue; value uniform 0;"
    case $model in
        kEpsilon)
            field "$c" volScalarField epsilon "[0 2 -3 0 0 0 0]" "uniform 0.05" \
                "type atmEpsilonWallFunction; kappa 0.4; Cmu 0.09; z0 uniform 0.1; value uniform 0.05;" "type slip;" ;;
        kOmegaSST)
            field "$c" volScalarField omega "[0 0 -1 0 0 0 0]" "uniform 0.07" \
                "type atmOmegaWallFunction; kappa 0.4; Cmu 0.09; z0 uniform 0.1; value uniform 0.07;" "type slip;" ;;
    esac
}

fieldsOf() {
    case $1 in
        kEpsilon) echo "U p_rgh T k epsilon nut alphat" ;;
        kOmegaSST) echo "U p_rgh T k omega nut alphat ObukhovLength" ;;
        kL) echo "U p_rgh T k L Rt nut alphat" ;;
    esac
}
MODELS="kEpsilon kOmegaSST kL"
OMEGA=5.65e-05

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for model in $MODELS; do
        of=$WORK/of_$model
        makeCase "$of" $model $OMEGA
        (cd "$of" && blockMesh > log.blockMesh 2>&1 && buoyantBoussinesqSimpleFoam > log.run 2>&1) ||
            { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
        mkdir -p "$REF/$model/$END"
        for f in $(fieldsOf $model); do cp "$of/$END/$f" "$REF/$model/$END/"; done
    done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
fail=0
for model in $MODELS; do
    c=$WORK/$model
    makeCase "$c" $model $OMEGA
    if runCase "$c" -strict; then
        echo "-- $model"
        # shellcheck disable=SC2046
        python3 "$FIELDS" "$c/$END" "$REF/$model/$END" "$TOL" $(fieldsOf $model) || fail=1
    else
        fail=1
    fi
done
ctl=$WORK/kEpsilon_control
makeCase "$ctl" kEpsilon 5.9325e-05
if runCase "$ctl"; then
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$ctl/$END" "$REF/kEpsilon/$END" "$TOL" $(fieldsOf kEpsilon) > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (Coriolis Omega +5%) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (Coriolis Omega +5%): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 atmospheric models validation: PASS" ||
    { echo "v2412 atmospheric models validation: FAIL"; exit 1; }
