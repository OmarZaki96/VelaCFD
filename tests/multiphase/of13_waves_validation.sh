#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's wave conditions and wave damping against
# stored OpenFOAM 13 results. 2-D channels initialised by setWaves
# (VelaCFD's `vela setWaves`, gated bit-identical by setWaves):
#   wave      incompressibleVoF, Airy waves entering through waveAlpha and
#             waveVelocity, outletPhaseMeanVelocity outlet, an open top
#             (prghTotalPressure with pressureInletOutletVelocity and a
#             tangentialVelocity Function1), isotropicDamping towards the
#             outlet, CrankNicolson with a ramped ocCoeff Function1,
#             interfaceCompression, MULESCorr with alphaApplyPrevCorr,
#             4 steps from a moving interface (OpenFOAM 13 copies rho after
#             the first alpha solve as its first old time, and advances the
#             Crank-Nicolson ddt0 fields once per step);
#   forced    the wave case with a waveForcing fvModel (liquid fraction and
#             velocity forced toward the waves, the continuity-error
#             momentum term with a Crank-Nicolson fvc::ddt(rho));
#   vertical  the channel with Stokes2 waves, verticalDamping and Euler,
#             3 steps;
#   subSurface incompressibleFluid with Stokes5 velocities on the inlet and
#             top (waveVelocity) and a pressureInletOutletVelocity outlet,
#             3 steps.
# The mesh points are OpenFOAM 13 blockMesh's (stored). The forcing models
# have writeForceFields on: their <type>:scale and <type>:forceCoeff files
# (written once, in the start time directory) are compared as files.
# Must-fail control: the wave case with ocCoeff value 0.9 -> 0.89.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/of13_waves_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_waves_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_waves_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13Waves"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_WAVES_TOL:-1e-8}
CASES=${VELA_OF13_WAVES_CASES:-wave forced vertical subSurface}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

endTime() { case $1 in wave | forced) echo 0.2 ;; *) echo 0.15 ;; esac; }
names() { [ "$1" = subSurface ] && echo "U p phi" || echo "U p_rgh alpha.water phi"; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$f"
}

solution() {  # file vof
    { header dictionary fvSolution
      echo 'solvers'
      echo '{'
      if [ "$2" = 1 ]; then
          echo '    "alpha.water.*" { nCorrectors 2; nSubCycles 1; MULESCorr yes; alphaApplyPrevCorr yes;'
          echo '        MULES { nIter 3; } solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }'
          echo '    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }'
      else
          echo '    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }'
      fi
      echo '    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000; }'
      echo '}'
      echo 'PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }'
    } > "$1"
}

control() {  # file solver endTime
    { header dictionary controlDict
      cat <<EOF
solver $2;
startFrom startTime; startTime 0; stopAt endTime; endTime $3; deltaT 0.05;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1;
EOF
      if [ "$2" = incompressibleVoF ]; then echo "maxAlphaCo 1;"; fi
    } > "$1"
}

channel() {  # dir: blockMeshDict, x 0..600, y -40..20, 40 x 40 cells
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 -40 -5) (600 -40 -5) (600 20 -5) (0 20 -5) (0 -40 5) (600 -40 5) (600 20 5) (0 20 5) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 40 1) simpleGrading (1 1 1) );
defaultPatch { name frontAndBack; type empty; }
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((2 6 5 1)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type patch; faces ((3 7 6 2)); }
);
EOF
    } > "$1/system/blockMeshDict"
}

vofCase() {  # dir variant ocCoeffValue
    local c=$1 v=$2 forced=0
    # forced: the wave case with a waveForcing fvModel as well.
    [ "$v" = forced ] && { forced=1; v=wave; }
    channel "$c"
    control "$c/system/controlDict" incompressibleVoF "$(endTime "$v")"
    solution "$c/system/fvSolution" 1
    local ddt='default Euler;'
    [ "$v" = wave ] && ddt="default CrankNicolson ocCoeff { type scale; scale linearRamp; duration 1; value $3; };"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { $ddt }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary setWavesDict; echo 'alpha alpha.water;'; } > "$c/system/setWavesDict"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary waveProperties
      if [ "$v" = wave ]; then
          echo 'origin (0 0 0); direction (1 0 0); UMean (1 0 0);'
          echo 'waves ( Airy { length 150; amplitude 1.5; phase 0; angle 0; } );'
      else
          echo 'origin (0 0 0); direction (1 0 0); UMean (0.5 0 0);'
          echo 'waves ( Stokes2 { length 120; amplitude 1.2; phase 0.4; angle 0; depth 40; } );'
      fi
      echo 'scale table ((400 1) (600 0)); crossScale constant 1;'
    } > "$c/constant/waveProperties"
    { header dictionary fvModels
      if [ "$v" = wave ]; then
          cat <<'EOF'
damping
{
    type isotropicDamping;
    origin (600 0 0); direction (1 0 0);
    scale { type halfCosineRamp; start 0; duration 200; }
    value (1 0 0);
    lambda 0.5;
    writeForceFields true;
}
EOF
          if [ "$forced" = 1 ]; then cat <<'EOF'
forcing
{
    type waveForcing;
    libs ("libwaves.so");
    liquidPhase water;
    origin (600 0 0); direction (-1 0 0);
    scale { type halfCosineRamp; start 0; duration 300; }
    lambda 0.5;
    writeForceFields true;
}
EOF
          fi
      else
          cat <<'EOF'
damping
{
    type verticalDamping;
    origin (600 0 0); direction (1 0 0);
    scale { type halfCosineRamp; start 0; duration 200; }
    lambda 0.5;
    writeForceFields true;
}
EOF
      fi
    } > "$c/constant/fvModels"
    local tv='tangentialVelocity { type uniform; value (1 0 0); }'
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' \
        'left { type waveVelocity; libs ("libwaves.so"); }' \
        'right { type outletPhaseMeanVelocity; UnMean 1; alpha alpha.water; }' \
        "top { type pressureInletOutletVelocity; $tv value uniform (1 0 0); }" \
        'bottom { type noSlip; }'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' \
        'left { type waveAlpha; libs ("libwaves.so"); inletOutlet true; }' \
        '"(right|bottom)" { type zeroGradient; }' \
        'top { type inletOutlet; inletValue uniform 0; value uniform 0; }'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' \
        '"(left|right|bottom)" { type fixedFluxPressure; value uniform 0; }' \
        'top { type prghTotalPressure; p0 uniform 0; }'
}

subCase() {  # dir
    local c=$1
    channel "$c"
    control "$c/system/controlDict" incompressibleFluid "$(endTime subSurface)"
    solution "$c/system/fvSolution" 0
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
    # setWaves writes U from the liquid velocities below the surface at y 30
    # (the whole channel is under water).
    { header dictionary setWavesDict; echo 'alpha alpha;'; } > "$c/system/setWavesDict"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu 1e-06;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary waveProperties
      echo 'origin (0 30 0); direction (1 0 0); UMean (0 0 0);'
      echo 'waves ( Stokes5 { length 90; amplitude 2; phase 0.8; angle 0; depth 70; } );'
      echo 'scale table ((400 1) (600 0));'
    } > "$c/constant/waveProperties"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        '"(left|top)" { type waveVelocity; libs ("libwaves.so"); }' \
        'right { type pressureInletOutletVelocity; value uniform (0 0 0); }' \
        'bottom { type noSlip; }'
    field "$c/0/alpha" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' \
        '"(left|right|top|bottom)" { type zeroGradient; }'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' \
        '"(left|top|bottom)" { type zeroGradient; }' \
        'right { type fixedValue; value uniform 0; }'
}

setUp() {  # dir case [ocCoeff]
    rm -rf "$1"; mkdir -p "$1/0" "$1/constant" "$1/system"
    if [ "$2" = subSurface ]; then subCase "$1"; else vofCase "$1" "$2" "${3:-0.9}"; fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        mkdir -p "$REF/$k"
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && setWaves > log.setWaves 2>&1 &&
            foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; tail -n 30 "$WORK/ref-$k"/log.*; exit 1; }
        e=$(endTime "$k")
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$e/$f" > "$REF/$k/$f.gz"; done
        for f in "$WORK/ref-$k/0/"*:scale "$WORK/ref-$k/0/"*:forceCoeff; do
            [ -f "$f" ] && gzip -9 -n -c "$f" > "$REF/$k/${f##*/}.gz"
        done
    done
    gzip -9 -n -c "$WORK/ref-wave/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" setWaves > log.setWaves 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for k in $CASES; do
    e=$(endTime "$k")
    r="$WORK/reference-$k/$e"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $(names "$k"); do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$k" "$k"
    runVela "$WORK/case-$k"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$k/$e" "$r" "$TOL" $(names "$k"); then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    # writeForceFields: <type>:scale and <type>:forceCoeff written once in
    # the start time directory (same files, apart from the banner).
    for g in "$REF/$k/"*:*.gz; do
        [ -f "$g" ] || continue
        f=${g##*/}; f=${f%.gz}
        if [ -f "$WORK/case-$k/0/$f" ] &&
            cmp -s <(sed -n '/^FoamFile/,$p' "$WORK/case-$k/0/$f") <(gunzip -c "$g" | sed -n '/^FoamFile/,$p'); then
            echo "PASS $k 0/$f"
        else
            echo "FAIL $k 0/$f"; fail=1
        fi
    done
done

if [[ " $CASES " == *" wave "* ]]; then
    setUp "$WORK/control" wave 0.89
    runVela "$WORK/control"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control/$(endTime wave)" "$WORK/reference-wave/$(endTime wave)" "$TOL" \
        $(names wave) > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"
        echo "must-fail control PASSED: the comparison cannot see ocCoeff"; fail=1
    else
        echo "PASS must-fail control (ocCoeff value 0.9 -> 0.89)"
    fi
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 waves validation: PASS" ||
    { echo "== OpenFOAM 13 waves validation: FAIL"; exit 1; }
