#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of boundary conditions whose behaviour changed between
# OpenFOAM releases (or that VelaCFD got wrong in every release), against
# stored results of the release each case is written for (the controlDict
# banner selects it):
#   v2412Blend (v2412): wall-function blending (nutkWallFunction tanh,
#     nutUWallFunction binomial with n 3, epsilonWallFunction exponential),
#     kLowReWallFunction reading its own kappa, uniformFixedGradient's start
#     (the value entry and a zero gradient until the first update), and
#     flowRateInletVelocity reading `profile` (ESI only);
#   v2412SST (v2412): omegaWallFunction blending exponential, and blended
#     false not read (binomial stays), nutkWallFunction blending max;
#   v1912Pressure (v1912): pressureNormalInletOutletVelocity with
#     totalPressure at the inlet and pressureDirectedInletOutletVelocity at
#     the outlet, which keep their file value (valueFraction 0) until their
#     first evaluation: the first stress gradient sees it;
#   v1912OutletInlet (v1912): outletInlet velocity at an outflow outlet is
#     not assignable in any release (HbyA keeps it, U = HbyA - rAU grad p
#     overwrites it);
#   of13Walls (OpenFOAM 13): nutUSpaldingWallFunction ignores maxIter and
#     tolerance (fixed 10 and 0.01), nutURoughWallFunction with per-face Ks
#     and Cs, flowRateInletVelocity ignores extrapolateProfile, fixedMean
#     evaluated at construction;
#   of13Ramp (OpenFOAM 13): surfaceNormalFixedValue ignores ramp (ESI
#     only), nutUWallFunction's yPlus iteration (viscous start sqrt(Re),
#     tolerance 1e-4, 20 iterations);
#   v1912MassOutlet (v1912): flowRateOutletVelocity with massFlowRate and
#     a constant rhoOutlet (both flow-rate sums weighted by the density);
#   v2412Swirl / of13Swirl: swirlFlowRateInletVelocity in its two forms
#     (OpenFOAM.com flowRate + rpm about the face normal; Foundation
#     volumetricFlowRate, radialVelocity, tangentialVelocity or rpm, no
#     value entry: evaluated at construction; the Foundation form's axial
#     velocity is along `axis`, so of13Swirl's axis is the inflow direction:
#     about the empty direction the inlet carries no net flow and the outlet
#     flux is round-off, whose sign picks each inletOutlet face);
#   v1912Decomposed (v1912, 2 processors split along the channel, so each
#     has a patch without faces): decomposePar gives uniformTotalPressure
#     p0 at the start time (its mapping constructor) and keeps
#     uniformFixedValue's value entry; pressureInletVelocity and fixedMean
#     on a processor without their faces;
#   v2412Decomposed (v2412, as above): decomposePar starts an inletOutlet
#     without a value entry from the cells next to the patch (v2412's
#     extrapolateInternal), and a fanPressure outlet with an inline
#     fanCurve table, plus the decomposePar rules above;
#   of13Decomposed (OpenFOAM 13, as above): decomposePar writes
#     pressureInletOutletVelocity's tangentialVelocity as the Function1 it
#     is in OpenFOAM 13 (a field in v1912/v2412), uniformTotalPressure p0
#     at the start time. No wall functions: OpenFOAM 13's own near-wall
#     distance (nearWallDist) changes with the decomposition (~5e-7 in nut
#     next to a processor cut; VelaCFD gives its serial value).
# Every case: a 2-D channel (480 cells graded to both walls), simpleFoam /
# incompressibleFluid, kEpsilon or kOmegaSST, upwind (no limiter ties on
# the uniform initial fields), five SIMPLE iterations with tight solver
# tolerances. Must-fail control: each case with kEpsilon C1 1.44 -> 1.4401
# (kOmegaSST beta1 0.075 -> 0.0751).
#
# MAKE_REFERENCE=1 with an OpenFOAM release sourced rewrites the stored
# results of the cases written for that release.
#
# Usage: tests/io/bc_version_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "bc_version_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: bc_version_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/bcVersions"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BC_TOL:-1e-9}
END=5
CASES=${VELA_BC_CASES:-"v2412Blend v2412SST v1912Pressure v1912OutletInlet of13Walls of13Ramp v1912Decomposed v2412Decomposed of13Decomposed v1912MassOutlet v2412Swirl of13Swirl"}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
decomposed() { case "$1" in *Decomposed) return 0 ;; esac; return 1; }

release() {  # case -> v2412 | v1912 | 13
    case "$1" in v2412*) echo v2412 ;; v1912*) echo v1912 ;; of13*) echo 13 ;; esac
}
foundation() { [ "$(release "$1")" = 13 ]; }
model() { case "$1" in *SST) echo kOmegaSST ;; *) echo kEpsilon ;; esac; }
names() { if [ "$(model "$1")" = kOmegaSST ]; then echo "U p k omega nut"; else echo "U p k epsilon nut"; fi; }

header() {  # class object release
    if [ "$3" = 13 ]; then
        printf '// openfoam.org Version: 13\n'
    else
        printf '// www.openfoam.com Version: %s\n' "$3"
    fi
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# field <file> <class> <dims> <internal> <inlet> <outlet> <upperWall> <lowerWall>
field() {
    { header "$2" "$(basename "$1")" "$REL"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    upperWall { %s }\n    lowerWall { %s }\n' "$5" "$6" "$7" "$8"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

setUp() {  # dir case control(0|1)
    local c=$1 m coeff
    REL=$(release "$2"); m=$(model "$2")
    if [ "$m" = kOmegaSST ]; then
        coeff="beta1 0.075;"; [ "$3" = 1 ] && coeff="beta1 0.0751;"
    else
        coeff="C1 1.44;"; [ "$3" = 1 ] && coeff="C1 1.4401;"
    fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict "$REL"
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 -0.0005) (0.2 0 -0.0005) (0.2 0.01 -0.0005) (0 0.01 -0.0005)
    (0 0 0.0005) (0.2 0 0.0005) (0.2 0.01 0.0005) (0 0.01 0.0005)
    (0.2 0.02 -0.0005) (0 0.02 -0.0005) (0.2 0.02 0.0005) (0 0.02 0.0005)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (30 8 1) simpleGrading (1 4 1)
    hex (3 2 8 9 7 6 10 11) (30 8 1) simpleGrading (1 0.25 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3) (3 7 11 9)); }
    outlet { type patch; faces ((1 2 6 5) (2 8 10 6)); }
    upperWall { type wall; faces ((9 11 10 8)); }
    lowerWall { type wall; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (3 9 8 2) (4 5 6 7) (7 6 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict "$REL"
      if foundation "$2"; then echo "solver incompressibleFluid;"; else echo "application simpleFoam;"; fi
      cat <<EOF
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes "$REL"
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution "$REL"
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
EOF
    } > "$c/system/fvSolution"
    if decomposed "$2"; then
        { header dictionary decomposeParDict "$REL"
          echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }'
        } > "$c/system/decomposeParDict"
    fi
    if foundation "$2"; then
        { header dictionary physicalProperties "$REL"; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5;'; } \
            > "$c/constant/physicalProperties"
        { header dictionary momentumTransport "$REL"
          printf 'simulationType RAS;\nRAS { model %s; turbulence on; printCoeffs off; %sCoeffs { %s } }\n' "$m" "$m" "$coeff"
        } > "$c/constant/momentumTransport"
    else
        { header dictionary transportProperties "$REL"; echo 'transportModel Newtonian; nu 1e-5;'; } \
            > "$c/constant/transportProperties"
        { header dictionary turbulenceProperties "$REL"
          printf 'simulationType RAS;\nRAS { RASModel %s; turbulence on; printCoeffs off; %sCoeffs { %s } }\n' "$m" "$m" \
              "$coeff"
        } > "$c/constant/turbulenceProperties"
    fi

    # Defaults, then each case's conditions.
    local Ui='uniform (0 0 0)' Uin='type fixedValue; value uniform (10 0 0);' Uout='type zeroGradient;'
    local pin='type zeroGradient;' pout='type fixedValue; value uniform 0;' kout=''
    local kU='type kqRWallFunction; value uniform 0.375;' eU='type epsilonWallFunction; value uniform 14.855;'
    local oU='type omegaWallFunction; value uniform 440.15;' nU='type nutkWallFunction; value uniform 0;'
    local kL=$kU eL=$eU oL=$oU nL=$nU
    case "$2" in
        v2412Blend)
            nU='type nutkWallFunction; blending tanh; value uniform 0;'
            nL='type nutUWallFunction; blending binomial; n 3; value uniform 0;'
            eU='type epsilonWallFunction; blending exponential; value uniform 14.855;'
            kL='type kLowReWallFunction; kappa 0.39; value uniform 0.375;'
            pin='type uniformFixedGradient; uniformGradient constant 100; value uniform 0;'
            Uin='type flowRateInletVelocity; volumetricFlowRate 2e-4; profile turbulentBL; value uniform (10 0 0);' ;;
        v2412SST)
            oU='type omegaWallFunction; blending exponential; value uniform 440.15;'
            oL='type omegaWallFunction; blended false; value uniform 440.15;'
            nL='type nutkWallFunction; blending max; value uniform 0;' ;;
        v1912Pressure)
            Uin='type pressureNormalInletOutletVelocity; value uniform (10 0 0);'
            pin='type totalPressure; p0 uniform 50; value uniform 50;'
            Uout='type pressureDirectedInletOutletVelocity; inletDirection uniform (1 0.1 0); value uniform (10 0 0);' ;;
        v1912OutletInlet)
            Uout='type outletInlet; outletValue uniform (10 0 0); value uniform (10 0 0);' ;;
        v1912MassOutlet)
            Uout='type flowRateOutletVelocity; massFlowRate 1.5; rhoOutlet 1000; value uniform (0 0 0);' ;;
        v2412Swirl)
            Uin='type swirlFlowRateInletVelocity; origin (0 0.01 0); axis (0 0 1); flowRate table ((0 2e-4) (10 3e-4)); rpm constant 3000; value uniform (10 0 0);' ;;
        of13Swirl)
            # The axis leans towards the inlet normal: with axis (0 0 1) no net flow enters, and an
            # outlet face at the centre line then flows in or out by round-off alone.
            Uin='type swirlFlowRateInletVelocity; origin (0 0.01 0); axis (0.5 0 1); volumetricFlowRate 2e-4; radialVelocity constant -0.2; rpm 3000;' ;;
        v1912Decomposed)
            Uin='type pressureInletVelocity; value uniform (10 0 0);'
            pin='type uniformTotalPressure; p0 table ((0 40) (10 60)); value uniform 50;'
            Uout='type uniformFixedValue; uniformValue table ((0 (5 0 0)) (10 (15 0 0))); value uniform (10 0 0);'
            pout='type fixedMean; meanValue 5; value uniform 0;' ;;
        v2412Decomposed)
            Ui='uniform (10 0 0)'
            pin='type uniformTotalPressure; p0 table ((0 40) (10 60)); value uniform 50;'
            Uin='type pressureInletOutletVelocity; value uniform (10 0 0);'
            kout='type inletOutlet; inletValue uniform 0.2;'
            pout='type fanPressure; direction out; p0 uniform 0; fanCurve table ((0 30) (0.001 0)); value uniform 0;' ;;
        of13Decomposed)
            Ui='uniform (10 0 0)'
            pin='type uniformTotalPressure; p0 table ((0 40) (10 60)); value uniform 50;'
            Uin='type pressureInletVelocity; value uniform (10 0 0);'
            Uout='type pressureInletOutletVelocity; tangentialVelocity uniform (0 1 0); value uniform (10 0 0);'
            kU='type fixedValue; value uniform 1e-10;' kL=$kU
            eU='type zeroGradient;' eL=$eU
            nU='type calculated; value uniform 0;' nL=$nU ;;
        of13Walls)
            Ui='uniform (5 0.1 0)'
            nU='type nutUSpaldingWallFunction; maxIter 3; tolerance 1e-3; value uniform 0;'
            nL='type nutURoughWallFunction; Ks uniform 5e-3; Cs uniform 0.5; value uniform 0;'
            Uin='type flowRateInletVelocity; volumetricFlowRate 2e-4; extrapolateProfile yes; value uniform (10 0 0);'
            pout='type fixedMean; meanValue 5; value uniform 0;' ;;
        of13Ramp)
            Uin='type surfaceNormalFixedValue; refValue uniform -10; ramp table ((0 0.2) (10 1)); value uniform (10 0 0);'
            nU='type nutUWallFunction; value uniform 0;' nL=$nU ;;
    esac
    local io='type inletOutlet; inletValue uniform'
    [ -n "${kout:-}" ] || kout="$io 0.375; value uniform 0.375;"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' "$Ui" "$Uin" "$Uout" 'type noSlip;' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' "$pin" "$pout" 'type zeroGradient;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.375' 'type fixedValue; value uniform 0.375;' \
        "$kout" "$kU" "$kL"
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 14.855' 'type fixedValue; value uniform 14.855;' \
        "$io 14.855; value uniform 14.855;" "$eU" "$eL"
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 440.15' 'type fixedValue; value uniform 440.15;' \
        "$io 440.15; value uniform 440.15;" "$oU" "$oL"
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' "$nU" "$nL"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    have=${WM_PROJECT_VERSION:?source an OpenFOAM release first}
    case "$have" in v*) ;; *) have=${have%%.*} ;; esac
    for k in $CASES; do
        [ "$(release "$k")" = "$have" ] || continue
        setUp "$WORK/ref-$k" "$k" 0
        if foundation "$k"; then run=foamRun; else run=simpleFoam; fi
        if decomposed "$k"; then
            (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
                $MPIRUN -np 2 $run -parallel > log.run 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
                { echo "OpenFOAM failed ($k)"; tail -20 "$WORK/ref-$k/log.run"; exit 1; }
        else
            (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && $run > log.run 2>&1) ||
                { echo "OpenFOAM failed ($k)"; tail -20 "$WORK/ref-$k/log.run"; exit 1; }
        fi
        mkdir -p "$REF/$k"
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$END/$f" > "$REF/$k/$f.gz"; done
        echo "reference $k written ($have)"
    done
    exit 0
fi

# Without -strict: several cases set keywords their release ignores
# (VelaCFD reads past them with a notice, as the release does silently).
runVela() {  # dir case
    if decomposed "$2"; then
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel > log.vela 2>&1 &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -20 "$1/log.vela"; return 1; }
    else
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
            { tail -20 "$1/log.vela"; return 1; }
    fi
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k/$END"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $(names "$k"); do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done

    setUp "$WORK/case-$k" "$k" 0
    # shellcheck disable=SC2046
    if runVela "$WORK/case-$k" "$k" && python3 "$FIELDS" "$WORK/case-$k/$END" "$r" "$TOL" $(names "$k"); then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi

    setUp "$WORK/control-$k" "$k" 1
    runVela "$WORK/control-$k" "$k" || { echo "FAIL $k: control did not run"; fail=1; continue; }
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-$k/$END" "$r" "$TOL" $(names "$k") > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the changed coefficient ($k)"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done

[ "$fail" = 0 ] && echo "== boundary-condition version validation: PASS" ||
    { echo "== boundary-condition version validation: FAIL"; exit 1; }
