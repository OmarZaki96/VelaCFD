#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleDriftFlux solver module
# against stored OpenFOAM 13 results. The module has its own algorithm
# (not driftFluxFoam's): the alpha predictor and MULES limiter of the
# twoPhaseSolver, the drift flux added to the high-order alpha flux only,
# an implicit alpha diffusion solve, the drift velocity formed at the end of
# the predictor from the mixture acceleration Vc (g - U & grad(U)), and an
# initial flux correction (pcorr).
# The cases: a 2-D settling channel, sludge entering at the left, an outlet
# at the right, a no-slip floor and a slip free surface, 12 time steps.
#   laminar    BinghamPlastic mixture, simple relative velocity, with a
#              momentum predictor
#   turbulent  plastic mixture, general relative velocity, buoyantKEpsilon
# Must-fail control: laminar with Vc 2.0e-4 -> 2.002e-4.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_drift_flux_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_drift_flux_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_drift_flux_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationDriftFlux"
FIELDS="$HERE/../solvers/compare_fields.py"
# 1e-8: the k-epsilon wall cells amplify round-off (nut 1.2e-9 after 12 steps).
TOL=${VELA_DRIFT13_TOL:-1e-8}
END=0.6
CASES="laminar turbulent"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

names() {  # case
    case $1 in
        laminar) echo "p_rgh U alpha.sludge Udm" ;;
        turbulent) echo "p_rgh U alpha.sludge Udm k epsilon nut" ;;
    esac
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet floor surface
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    floor { %s }\n    surface { %s }\n' "$5" "$6" "$7" "$8"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

setUp() {  # dir case Vc
    local c=$1 kind=$2 vc=$3
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.6 0 0) (0.6 0.2 0) (0 0.2 0) (0 0 0.01) (0.6 0 0.01) (0.6 0.2 0.01) (0 0.2 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 10 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    floor { type wall; faces ((1 5 4 0)); }
    surface { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleDriftFlux;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.05;
writeControl timeStep; writeInterval 12; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(tauDm) Gauss linear;
    div(phi,alpha) Gauss vanLeer;
    div(rhoPhi,k) Gauss limitedLinear 1;
    div(rhoPhi,epsilon) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    local predictor=no
    [ "$kind" = laminar ] && predictor=yes
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.sludgeDiffusion(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "alpha.sludge(Final)?"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; alphaApplyPrevCorr yes;
        MULES { nIter 3; globalBounds yes; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; minIter 1;
    }
    "(p_rgh|pcorr)(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; minIter 1; }
}
PIMPLE { momentumPredictor $predictor; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary physicalProperties.water; echo 'viscosityModel Newtonian; nu 1.1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    if [ "$kind" = laminar ]; then
        { header dictionary phaseProperties
          echo "phases (sludge water); relativeVelocityModel simple;"
          echo "simpleCoeffs { Vc $vc; a 210; }"
        } > "$c/constant/phaseProperties"
        { header dictionary physicalProperties.sludge
          echo 'viscosityModel BinghamPlastic; rho 1850;'
          echo '"(plastic|BinghamPlastic)Coeffs" { coeff 0.0003; exponent 150; BinghamCoeff 0.0004;'
          echo '    BinghamExponent 900; BinghamOffset 0; muMax 5; }'
        } > "$c/constant/physicalProperties.sludge"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    else
        { header dictionary phaseProperties
          echo "phases (sludge water); relativeVelocityModel general;"
          echo "generalCoeffs { Vc $vc; a 210; a1 0.2; residualAlpha 0.0005; }"
        } > "$c/constant/phaseProperties"
        { header dictionary physicalProperties.sludge
          echo 'viscosityModel plastic; rho 1850;'
          echo 'plasticCoeffs { coeff 0.0003; exponent 150; muMax 5; }'
        } > "$c/constant/physicalProperties.sludge"
        { header dictionary momentumTransport
          echo 'simulationType RAS; RAS { model buoyantKEpsilon; turbulence on; buoyantKEpsilonCoeffs { Cg 0.8; } }'
        } > "$c/constant/momentumTransport"
        field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 2e-5' 'type fixedValue; value uniform 2e-5;' \
            'type inletOutlet; inletValue uniform 2e-5; value uniform 2e-5;' \
            'type kqRWallFunction; value uniform 2e-5;' 'type zeroGradient;'
        field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 3e-6' 'type fixedValue; value uniform 3e-6;' \
            'type inletOutlet; inletValue uniform 3e-6; value uniform 3e-6;' \
            'type epsilonWallFunction; value uniform 3e-6;' 'type zeroGradient;'
        field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
            'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;' 'type calculated; value uniform 0;'
    fi
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type fixedValue; value uniform (0.03 0 0);' \
        'type zeroGradient;' 'type noSlip;' 'type slip;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        'type fixedValue; value uniform 0;' 'type fixedFluxPressure; value uniform 0;' \
        'type fixedFluxPressure; value uniform 0;'
    field "$c/0/alpha.sludge" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0.0015' 'type fixedValue; value uniform 0.004;' \
        'type zeroGradient;' 'type zeroGradient;' 'type zeroGradient;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        setUp "$WORK/ref-$k" "$k" 2.0e-4
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($k)"; exit 1; }
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$END/$f" > "$REF/$k.$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

reference() {  # case -> dir
    local r="$WORK/reference-$1/$END"
    rm -rf "$WORK/reference-$1"; mkdir -p "$r"
    for f in $(names "$1"); do gunzip -c "$REF/$1.$f.gz" > "$r/$f"; done
    echo "$r"
}

fail=0
for k in $CASES; do
    r=$(reference "$k")
    setUp "$WORK/$k" "$k" 2.0e-4
    runVela "$WORK/$k"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/$k/$END" "$r" "$TOL" $(names "$k"); then
        echo "PASS $k settling channel"
    else
        echo "FAIL $k settling channel"; fail=1
    fi
done

r=$(reference laminar)
setUp "$WORK/control" laminar 2.002e-4
runVela "$WORK/control"
# shellcheck disable=SC2046
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $(names laminar) > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see Vc"; fail=1
else
    echo "PASS must-fail control (Vc 2.0e-4 -> 2.002e-4)"
fi

[ "$fail" = 0 ] && echo "== foundation incompressibleDriftFlux validation: PASS" ||
    { echo "== foundation incompressibleDriftFlux validation: FAIL"; exit 1; }
