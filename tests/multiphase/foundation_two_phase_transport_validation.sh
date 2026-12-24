#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's `simulationType twoPhaseTransport;` in
# incompressibleVoF and compressibleVoF cases (the form of the two climbingRod
# tutorials): each phase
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
#   compressibleMaxwell  maxwell in compressibleVoF (rhoConst phases with
#            constant transport, the energy equation at rest); the top is a
#            no-slip lid under a fixed total pressure, because on an open top
#            with no flow the sign of a ~1e-16 face flux picks the velocity
#            condition (OpenFOAM 13 itself flips it with round-off)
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

# makeCase dir model (maxwell|stokes|compressibleMaxwell)
makeCase() {
    local c=$1 model=$2 comp=0
    if [ "$model" = compressibleMaxwell ]; then model=maxwell; comp=1; fi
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
      if [ $comp = 1 ]; then echo "solver compressibleVoF;"; else echo "solver incompressibleVoF;"; fi
      cat <<EOF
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
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
EOF
      if [ $comp = 1 ]; then
          cat <<'EOF'
    div(alphaRhoPhi,e) Gauss linearUpwind grad(e);
    div(alphaRhoPhi,T) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(alphaRhoPhi.liquid,sigma.liquid) Gauss linearUpwind limited;
    div(((alpha.liquid*rho.liquid)*sigma.liquid)) Gauss linear;
    div((((alpha.liquid*rho.liquid)*nuM)*grad(U))) Gauss linear;
    div((((alpha.liquid*rho.liquid)*(mu.liquid|rho.liquid))*dev2(T(grad(U))))) Gauss linear;
}
EOF
      else
          cat <<'EOF'
    div(alphaPhi.liquid,sigma.liquid) Gauss linearUpwind limited;
    div((alpha.liquid*sigma.liquid)) Gauss linear;
    div(((alpha.liquid*nuM)*grad(U))) Gauss linear;
    div(((alpha.liquid*nu.liquid)*dev2(T(grad(U))))) Gauss linear;
}
EOF
      fi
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
    "(sigma|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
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
    local p0=0 top='type pressureInletOutletVelocity; value uniform (0 0 0);'
    if [ $comp = 1 ]; then
        p0=1e5 top='type noSlip;'
        local tt='thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
            equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; }'
        { header dictionary physicalProperties.liquid
          echo "$tt mixture { specie { molWeight 18; } equationOfState { rho 900; }"
          echo "thermodynamics { Cp 4000; hf 0; } transport { mu 1.8; Pr 3; } }"
        } > "$c/constant/physicalProperties.liquid"
        { header dictionary physicalProperties.air
          echo "$tt mixture { specie { molWeight 28.9; } equationOfState { rho 1.2; }"
          echo "thermodynamics { Cp 1007; hf 0; } transport { mu 1.8e-05; Pr 0.7; } }"
        } > "$c/constant/physicalProperties.air"
        { header volScalarField T
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField {"
          echo "outerWall { type zeroGradient; } bottom { type zeroGradient; } rod { type zeroGradient; }"
          echo "atmosphere { type inletOutlet; inletValue uniform 300; value uniform 300; }"
          echo "back { type wedge; } front { type wedge; } }"
        } > "$c/0/T"
    else
        { header dictionary physicalProperties.liquid
          echo "viscosityModel constant; nu 2e-3; rho 900;"
        } > "$c/constant/physicalProperties.liquid"
        { header dictionary physicalProperties.air
          echo "viscosityModel constant; nu 1.5e-5; rho 1.2;"
        } > "$c/constant/physicalProperties.air"
    fi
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
      echo "atmosphere { $top } $wedges }"
    } > "$c/0/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform $p0; boundaryField {"
      echo "rod { type fixedFluxPressure; } outerWall { type fixedFluxPressure; } bottom { type fixedFluxPressure; }"
      echo "atmosphere { type prghTotalPressure; p0 uniform $p0; value uniform $p0; } $wedges }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform $p0; boundaryField {"
      echo "rod { type calculated; value uniform $p0; } outerWall { type calculated; value uniform $p0; }"
      echo "bottom { type calculated; value uniform $p0; } atmosphere { type calculated; value uniform $p0; } $wedges }"
    } > "$c/0/p"
    if [ "$model" = maxwell ]; then
        { header volSymmTensorField sigma.liquid
          echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform (0 0 0 0 0 0); boundaryField { $walls"
          echo "atmosphere { type inletOutlet; inletValue uniform (0 0 0 0 0 0); value uniform (0 0 0 0 0 0); } $wedges }"
        } > "$c/0/sigma.liquid"
    fi
}

fieldsOf() {  # name
    case $1 in
        maxwell) echo "U p_rgh p alpha.liquid sigma.liquid" ;;
        compressibleMaxwell) echo "U p_rgh p T alpha.liquid sigma.liquid" ;;
        *) echo "U p_rgh p alpha.liquid" ;;
    esac
}
CASES="maxwell stokes compressibleMaxwell"

setUp() {  # name -> $WORK/<name>
    rm -rf "${WORK:?}/$1"
    makeCase "$WORK/$1" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for name in $CASES; do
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

for name in $CASES; do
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
