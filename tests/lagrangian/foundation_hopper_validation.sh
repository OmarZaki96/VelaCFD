#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM Foundation (OpenFOAM 13) `functions`
# solver module running a colliding cloud on a frozen flow (after the
# hopperParticles tutorials), and of OpenFOAM 13's mapFieldsPar cloud
# mapping. OpenFOAM v1912, which CI installs, has neither, so the cases are
# compared with results OpenFOAM 13 computed for them, stored gzipped in
# tests/lagrangian/data/foundationHopper.
#
# Case fill: a 2-D slab hopper (a 100 x 120 mm bin over a funnel narrowing
# to a 20 mm closed slot, 6.2 mm deep, front and back walls), still air,
# gravity, 6 mm particles placed in staggered rows (manualInjection,
# 0.3 m/s downwards, some touching the back wall) that settle into the
# funnel; pairSpringSliderDashpot and wallLocalSpringSliderDashpot
# collisions with 12 resolution steps (collision sub-cycles), 200 steps of
# 5e-5 s. OpenFOAM 13 writes the time directory before the cloud moves (the
# cloud written at a time is the one of the step before), sub-cycles the
# collisions over step fractions with the full step's tangential overlap,
# locates injected particles from the cell centre tet by tet, writes the
# barycentric coordinates as `positions` and normalises the wall direction
# with DBL_EPSILON and the face centre of its face::areaAndCentre. The
# parcels at 0.005 s and 0.01 s are compared.
# Case map: `vela mapFieldsPar <fill> -sourceTime latestTime` (no
# -consistent, an empty patchMap and cuttingPatches) onto the emptying
# mesh: the same hopper at another resolution with a chute under the opened
# slot and an outlet patch. Each parcel goes to the target cell holding it
# and keeps its fields (collision records included).
# Case empty: the mapped cloud (restarted with its collision records,
# forces and angular momenta) run for 100 steps.
# Case rotate: the fill case with the whole mesh turning at 6 rad/s about
# z (solidBody rotatingMotion): OpenFOAM 13's sub-cycles track through the
# mesh motion by step fraction, the manual injection positions are located
# once in the mesh of the model's construction, the tets move between the
# mesh's old and current cell centres and the last sub-cycle's collisions
# take the positions in the current mesh.
# Must-fail control: the fill case with the particle density 964 -> 965.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun,
# mapFieldsPar) rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_hopper_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_hopper_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_hopper_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationHopper"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_HOPPER_TOL:-1e-9}
# The emptying run starts from the mapped cloud, which already differs from
# OpenFOAM's by the round-off the fill run grew (1e-10), and amplifies it.
TOL_EMPTY=${VELA_HOPPER_EMPTY_TOL:-1e-7}
# The rotating fill's collisions amplify round-off fast: in VelaCFD's own
# CPU run a change of 1e-15 (relative) in the mesh's omega moves parcel 174's
# U by 3.3e-9 (relative) at 0.01 s, and GPU builds, whose round-off differs
# from the CPU's, put that parcel 2.1e-9 off (an RTX A5000, 2026-12-29). GPU
# builds compare the rotating case at 1e-8; CPU builds at TOL.
TOL_ROTATE_GPU=${VELA_HOPPER_ROTATE_TOL:-1e-8}
FIELDS=positions,U,d,origId,angularMomentum
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# Hopper corners (mm): funnel from the 40..60 slot at y 0 to the full
# 0..100 width at y 40, bin up to y 160, 6.2 mm deep.
writeBlockMeshDict() {  # dir fill|empty
    local c=$1
    { header dictionary blockMeshDict
      echo 'convertToMeters 0.001;'
      echo 'vertices ('
      echo '  (0 40 0) (40 0 0) (60 0 0) (100 40 0) (100 160 0) (0 160 0)'
      echo '  (0 40 6.2) (40 0 6.2) (60 0 6.2) (100 40 6.2) (100 160 6.2) (0 160 6.2)'
      echo '  (40 -30 0) (60 -30 0) (40 -30 6.2) (60 -30 6.2)'
      echo ');'
      if [ "$2" = fill ]; then
          cat <<'EOF'
blocks
(
    hex (0 3 4 5 6 9 10 11) (16 18 1) simpleGrading (1 1 1)
    hex (1 2 3 0 7 8 9 6) (16 6 1) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((7 1 2 8) (6 0 1 7) (8 2 3 9) (6 11 5 0) (9 10 4 3) (10 4 5 11)); }
    frontAndBack { type wall; faces ((6 9 10 11) (7 8 9 6) (0 5 4 3) (0 3 2 1)); }
);
EOF
      else
          cat <<'EOF'
blocks
(
    hex (0 3 4 5 6 9 10 11) (14 21 1) simpleGrading (1 1 1)
    hex (1 2 3 0 7 8 9 6) (14 5 1) simpleGrading (1 1 1)
    hex (12 13 2 1 14 15 8 7) (14 4 1) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((6 0 1 7) (8 2 3 9) (6 11 5 0) (9 10 4 3) (10 4 5 11) (12 1 7 14) (13 15 8 2)); }
    frontAndBack { type wall; faces ((6 9 10 11) (7 8 9 6) (0 5 4 3) (0 3 2 1) (12 13 2 1) (14 7 8 15)); }
    outlet { type patch; faces ((12 14 15 13)); }
);
EOF
      fi
    } > "$c/system/blockMeshDict"
}

setUp() {  # dir fill|empty|rotate rho0
    local c=$1 kind=$2 patches
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    if [ "$kind" = rotate ]; then
        { header dictionary dynamicMeshDict
          echo 'mover { type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody;'
          echo '    solidBodyMotionFunction rotatingMotion; cellZone all; origin (0.05 0.06 0); axis (0 0 1);'
          echo '    omega 6; }'
        } > "$c/constant/dynamicMeshDict"
        kind=fill
    fi
    writeBlockMeshDict "$c" "$kind"
    { header dictionary controlDict
      echo 'solver functions; subSolver incompressibleFluid;'
      echo 'startFrom startTime; startTime 0; stopAt endTime;'
      if [ "$kind" = fill ]; then echo 'endTime 0.01;'; else echo 'endTime 0.005;'; fi
      echo 'deltaT 5e-05; writeControl timeStep; writeInterval 100; purgeWrite 0;'
      echo 'writeFormat ascii; writePrecision 15; writeCompression off;'
      echo 'timeFormat general; timePrecision 6; runTimeModifiable false;'
    } > "$c/system/controlDict"
    { header dictionary functions
      echo 'clouds { type fvModel; #includeModel clouds(name=fvModel) }'
    } > "$c/system/functions"
    { header dictionary fvSchemes
      echo 'ddtSchemes { default none; } gradSchemes { default none; } divSchemes { default none; }'
      echo 'laplacianSchemes { default none; } interpolationSchemes { default linear; }'
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; echo 'PIMPLE { correctMeshPhi no; pRefCell 0; pRefValue 0; }'; } \
        > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu 1.5e-05; rho 1.2;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    patches='walls { type noSlip; } frontAndBack { type noSlip; }'
    [ "$kind" = empty ] && patches="$patches outlet { type zeroGradient; }"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { $patches }"
    } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { walls { type zeroGradient; } frontAndBack { type zeroGradient; }'
      [ "$kind" = empty ] && echo 'outlet { type zeroGradient; }'
      echo '}'
    } > "$c/0/p"
    local inject='{}'
    if [ "$kind" = fill ]; then
        inject='{ model1 { type manualInjection; nParticle 1; SOI 0; positionsFile "cloudPositions";
              U0 (0 -0.3 0); sizeDistribution { type fixedValue; value 0.006; } } }'
        # Staggered rows 6.4 mm apart, 5 mm clear of the sloped walls; every
        # third particle 0.02 mm into the back wall.
        python3 - "$c/constant/cloudPositions" <<'PY'
import sys
pts = []
for j in range(14):
    y = 4.0 + 6.4 * j
    half = 10.0 + y if y < 40 else 50.0
    x0 = 50.0 - half + 5.0 + (3.2 if j % 2 else 0.0)
    x = x0
    while x <= 50.0 + half - 5.0:
        pts.append((x, y))
        x += 6.4
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object cloudPositions; }\n")
    f.write("%d\n(\n" % len(pts))
    for k, (x, y) in enumerate(pts):
        f.write("(%.6g %.6g %.6g)\n" % (x / 1000, y / 1000, 0.00298 if k % 3 == 0 else 0.0031))
    f.write(")\n")
PY
    fi
    { header dictionary cloudProperties
      cat <<EOF
type collidingCloud;
solution
{
    coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
    sourceTerms { schemes { } }
}
constantProperties { rho0 $3; youngsModulus 6e8; poissonsRatio 0.35; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels $inject
    dispersionModel none;
    patchInteractionModel none;
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel pairCollision;
    pairCollisionCoeffs
    {
        maxInteractionDistance 0.006;
        writeReferredParticleCloud no;
        pairModel pairSpringSliderDashpot;
        pairSpringSliderDashpotCoeffs
        {
            useEquivalentSize no; alpha 0.12; b 1.5; mu 0.52;
            cohesionEnergyDensity 0; collisionResolutionSteps 12;
        }
        wallModel wallLocalSpringSliderDashpot;
        wallLocalSpringSliderDashpotCoeffs
        {
            useEquivalentSize no; collisionResolutionSteps 12;
            walls { youngsModulus 1e10; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.43; cohesionEnergyDensity 0; }
            frontAndBack { youngsModulus 1e10; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.1; cohesionEnergyDensity 0; }
        }
    }
}
cloudFunctions {}
EOF
    } > "$c/constant/cloudProperties"
    { header dictionary mapFieldsDict; echo 'patchMap (); cuttingPatches ();'; } > "$c/system/mapFieldsDict"
}

# The stored clouds: case/time -> data/<case>.<time>.<field>.gz
STORE_FIELDS="positions U d origId angularMomentum"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref/fill" fill 964
    (cd "$WORK/ref/fill" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM fill failed"; exit 1; }
    setUp "$WORK/ref/empty" empty 964
    (cd "$WORK/ref/empty" && blockMesh > log.blockMesh 2>&1 &&
        mapFieldsPar ../fill -sourceTime latestTime > log.mapFieldsPar 2>&1 &&
        mkdir -p ../map && cp -r 0/lagrangian ../map/ && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM empty failed"; exit 1; }
    setUp "$WORK/ref/rotate" rotate 964
    (cd "$WORK/ref/rotate" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM rotate failed"; exit 1; }
    for ct in fill/0.005 fill/0.01 map/. empty/0.005 rotate/0.005 rotate/0.01; do
        d="$WORK/ref/$ct/lagrangian/cloud"
        [ "$ct" = map/. ] && d="$WORK/ref/map/lagrangian/cloud"
        name=$(echo "$ct" | tr '/' '.' | sed 's/\.\.$//')
        for f in $STORE_FIELDS; do gzip -9 -n -c "$d/$f" > "$REF/$name.$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

reference() {  # name -> directory with the stored cloud
    local out="$WORK/reference/$1" f
    rm -rf "$out"; mkdir -p "$out"
    for f in $STORE_FIELDS; do gunzip -c "$REF/$1.$f.gz" > "$out/$f"; done
    echo "$out"
}

compare() {  # name dir [tol]
    echo "-- $1"
    python3 "$CLOUD" "$(reference "$1")" "$2" "${3:-$TOL}" "$FIELDS"
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

fail=0
setUp "$WORK/fill" fill 964
runVela "$WORK/fill"
ok=0
for t in 0.005 0.01; do compare "fill.$t" "$WORK/fill/$t/lagrangian/cloud" || ok=1; done
if [ $ok = 0 ]; then echo "PASS fill"; else echo "FAIL fill"; fail=1; fi

setUp "$WORK/empty" empty 964
(cd "$WORK/empty" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" mapFieldsPar ../fill -sourceTime latestTime > log.mapFieldsPar 2>&1) ||
    { tail -20 "$WORK/empty/log.mapFieldsPar"; exit 1; }
if compare map "$WORK/empty/0/lagrangian/cloud"; then echo "PASS map"; else echo "FAIL map"; fail=1; fi
(cd "$WORK/empty" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$WORK/empty/log.vela"; exit 1; }
if compare empty.0.005 "$WORK/empty/0.005/lagrangian/cloud" "$TOL_EMPTY"; then echo "PASS empty"; else echo "FAIL empty"; fail=1; fi

setUp "$WORK/rotate" rotate 964
runVela "$WORK/rotate"
ok=0
tolRotate=$TOL
grep -q "(cuda backend)" "$WORK/rotate/log.vela" && tolRotate=$TOL_ROTATE_GPU
for t in 0.005 0.01; do compare "rotate.$t" "$WORK/rotate/$t/lagrangian/cloud" "$tolRotate" || ok=1; done
if [ $ok = 0 ]; then echo "PASS rotate"; else echo "FAIL rotate"; fail=1; fi

setUp "$WORK/control" fill 965
runVela "$WORK/control"
if compare fill.0.01 "$WORK/control/0.01/lagrangian/cloud" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the particle density"; fail=1
else
    echo "PASS must-fail control (rho0 964 -> 965)"
fi

[ "$fail" = 0 ] && echo "== foundation hopper validation: PASS" || { echo "== foundation hopper validation: FAIL"; exit 1; }
