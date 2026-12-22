#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's `simulationType twoPhaseTransport;` in
# incompressibleVoF cases (the form of the climbingRod tutorial): each phase
# reads its own constant/momentumTransport.<phase>, the momentum stress is
# the sum of the phases' alpha-weighted stresses times their densities, and
# a Maxwell phase transports its own stress sigma.<phase> with the phase
# flux alphaPhi.<phase>, optionally held near zero where the phase is absent
# by the phaseLimitStabilisation fvModel. OpenFOAM v1912, which CI installs,
# has no such model, so the cases are compared with results OpenFOAM 13's
# foamRun computed for the same cases, stored gzipped in
# tests/multiphase/data/foundationTwoPhaseTransport.
#
# Cases (a 5-degree wedge of an annulus, 20 x 32 cells, between a rod that
# turns at 30 rad/s and a still outer wall, a viscous liquid below air;
# 10 steps of 1 ms):
#   maxwell  liquid Maxwell (with phaseLimitStabilisation, stress advected
#            with linearUpwind and a cellLimited gradient), air Stokes
#   stokes   both phases Stokes (laminar default)
# Must-fail control: maxwell with lambda 0.0202 (of 0.02) must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_two_phase_transport_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_two_phase_transport_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_two_phase_transport_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationTwoPhaseTransport"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_TWO_PHASE_TRANSPORT_TOL:-1e-7}
END_TIME=0.01

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

# makeCase dir model (maxwell|stokes)
makeCase() {
    local c=$1 model=$2
    mkdir -p "$c/0" "$c/constant" "$c/system"
    # Wedge of 5 degrees about the y axis: radius 0.004..0.03, height 0.04.
    local s=0.04361938736533600 k=0.99904822158185780
    { header dictionary blockMeshDict
      python3 - "$s" "$k" <<'EOF'
import sys
s, k = float(sys.argv[1]), float(sys.argv[2])
def p(r, y, side): return "(%.17g %.17g %.17g)" % (r * k, y, side * r * s)
v = [p(0.004, 0, -1), p(0.03, 0, -1), p(0.03, 0.04, -1), p(0.004, 0.04, -1),
     p(0.004, 0, 1), p(0.03, 0, 1), p(0.03, 0.04, 1), p(0.004, 0.04, 1)]
print("vertices (" + " ".join(v) + ");")
print("""blocks (hex (0 1 2 3 4 5 6 7) (20 32 1) simpleGrading (1 1 1));
boundary
(
    rod { type wall; faces ((0 4 7 3)); }
    outerWall { type wall; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    back { type wedge; faces ((0 3 2 1)); }
    front { type wedge; faces ((4 5 6 7)); }
);""")
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues (volScalarFieldValue alpha.liquid 0);
regions ( boxToCell { box (-1 -1 -1) (1 0.025 1); fieldValues (volScalarFieldValue alpha.liquid 1); } );
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.001;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(alphaPhi.liquid,sigma.liquid) Gauss linearUpwind limited;
    div((alpha.liquid*sigma.liquid)) Gauss linear;
    div(((alpha.liquid*nuM)*grad(U))) Gauss linear;
    div(((alpha.air*nuEff.air)*dev2(T(grad(U))))) Gauss linear;
    div(((alpha.liquid*nuEff.liquid)*dev2(T(grad(U))))) Gauss linear;
    div(((alpha.liquid*nu.liquid)*dev2(T(grad(U))))) Gauss linear;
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
    "alpha.liquid.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; MULES { nIter 5; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "sigma.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType twoPhaseTransport;"
    } > "$c/constant/momentumTransport"
    { header dictionary momentumTransport.air
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport.air"
    { header dictionary momentumTransport.liquid
      if [ "$model" = maxwell ]; then
          echo "simulationType laminar; laminar { model Maxwell; nuM 0.02; lambda 0.02; }"
      else
          echo "simulationType laminar;"
      fi
    } > "$c/constant/momentumTransport.liquid"
    if [ "$model" = maxwell ]; then
        { header dictionary fvModels
          echo "stabilisation { type phaseLimitStabilisation; field sigma.liquid; rate rLambda.liquid; residualAlpha 5e-3; }"
        } > "$c/constant/fvModels"
    fi
    { header dictionary phaseProperties
      echo "phases (liquid air); sigma 0.03;"
    } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.liquid
      echo "viscosityModel constant; nu 2e-3; rho 900;"
    } > "$c/constant/physicalProperties.liquid"
    { header dictionary physicalProperties.air
      echo "viscosityModel constant; nu 1.5e-5; rho 1.2;"
    } > "$c/constant/physicalProperties.air"
    local wedges='back { type wedge; } front { type wedge; }'
    local walls='outerWall { type zeroGradient; } bottom { type zeroGradient; } rod { type zeroGradient; }'
    { header volScalarField alpha.liquid
      echo "dimensions []; internalField uniform 0; boundaryField { $walls"
      echo "atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; } $wedges }"
    } > "$c/0/alpha.liquid"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      echo "rod { type rotatingWallVelocity; origin (0 0 0); axis (0 1 0); omega 30; value uniform (0 0 0); }"
      echo "outerWall { type noSlip; } bottom { type noSlip; }"
      echo "atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); } $wedges }"
    } > "$c/0/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField {"
      echo "rod { type fixedFluxPressure; } outerWall { type fixedFluxPressure; } bottom { type fixedFluxPressure; }"
      echo "atmosphere { type prghTotalPressure; p0 uniform 0; value uniform 0; } $wedges }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField {"
      echo "rod { type calculated; value uniform 0; } outerWall { type calculated; value uniform 0; }"
      echo "bottom { type calculated; value uniform 0; } atmosphere { type calculated; value uniform 0; } $wedges }"
    } > "$c/0/p"
    if [ "$model" = maxwell ]; then
        { header volSymmTensorField sigma.liquid
          echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform (0 0 0 0 0 0); boundaryField { $walls"
          echo "atmosphere { type inletOutlet; inletValue uniform (0 0 0 0 0 0); value uniform (0 0 0 0 0 0); } $wedges }"
        } > "$c/0/sigma.liquid"
    fi
}

fieldsOf() {  # name
    if [ "$1" = maxwell ]; then echo "U p_rgh p alpha.liquid sigma.liquid"; else echo "U p_rgh p alpha.liquid"; fi
}

setUp() {  # name -> $WORK/<name>
    rm -rf "${WORK:?}/$1"
    makeCase "$WORK/$1" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for name in maxwell stokes; do
        setUp "$name"
        c=$WORK/$name
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
            foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for $name"; exit 1; }
        mkdir -p "$REF/$name"
        for f in $(fieldsOf "$name"); do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$name/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # name
    local c=$WORK/$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$c/log.vela"; exit 1; }
}

refDir() {  # name -> an unpacked copy of the reference
    local d=$WORK/ref/$1
    rm -rf "$d"; mkdir -p "$d"
    for f in $(fieldsOf "$1"); do gunzip -c "$REF/$1/$f.gz" > "$d/$f"; done
    echo "$d"
}

fail=0
compare() {  # label vela-time-dir ref-name
    if python3 "$FIELDS" "$2" "$(refDir "$3")" "$TOL" $(fieldsOf "$3"); then
        echo "PASS $1"
    else
        echo "FAIL $1"; return 1
    fi
}

for name in maxwell stokes; do
    setUp "$name"
    runVela "$name"
    compare "$name" "$WORK/$name/$END_TIME" "$name" || fail=1
done

# Must-fail control: the Maxwell relaxation time 0.02 -> 0.0202 must not
# match the reference.
rm -rf "$WORK/control"; cp -r "$WORK/maxwell" "$WORK/control"; rm -rf "${WORK:?}/control/$END_TIME"
sed -i 's/lambda 0.02;/lambda 0.0202;/' "$WORK/control/constant/momentumTransport.liquid"
(cd "$WORK/control" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if compare "control (lambda 1.01)" "$WORK/control/$END_TIME" maxwell > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the Maxwell stress"; fail=1
else
    echo "PASS must-fail control (Maxwell lambda)"
fi

[ $fail = 0 ] && echo "foundationTwoPhaseTransport: all cases passed" || { echo "foundationTwoPhaseTransport: FAILED"; exit 1; }
