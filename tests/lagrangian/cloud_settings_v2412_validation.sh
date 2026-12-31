#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 cloud settings that v1912 does not have and Vela ignored
# before (each only an "unread keyword" notice):
# - UrMax of standardWallInteraction: a rebounding parcel on a moving wall
#   (one with a wall velocity) whose speed relative to the wall is below
#   UrMax is removed;
# - `cumulative yes` of the general size distribution: the table's second
#   column is the cumulative probability, inverted linearly.
#
# The case: uncoupledKinematicParcelFoam (no drag, no gravity) in a 20 x 20
# cavity whose top is two walls, lidA moving at (1 0 0) and lidB at (3 0 0).
# 200 parcels, their diameters from a cumulative general distribution, leave
# the bottom wall at (0 2 0); with UrMax 3 those that reach lidA (relative
# speed 2.24) are removed and those on lidB (3.61) rebound.
# The cloud at 0.08 s must match the stored OpenFOAM v2412 cloud
# (tests/lagrangian/data/cloudSettingsV2412) within 1e-10.
# Must-fail controls: UrMax 2 (no parcel removed) and cumulative no must
# FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/cloud_settings_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "cloud_settings_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cloud_settings_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/cloudSettingsV2412"
CLOUDS="$HERE/../functionObjects/compare_clouds.py"
TOL=${VELA_URMAX_TOL:-1e-10}
END=0.08
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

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

makeCase() {  # <dir> <UrMax> <cumulative>
    local c=$1 ur=$2 cum=$3
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
scale 0.1;
vertices ( (0 0 0) (0.5 0 0) (1 0 0) (1 1 0) (0.5 1 0) (0 1 0)
           (0 0 0.1) (0.5 0 0.1) (1 0 0.1) (1 1 0.1) (0.5 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 4 5 6 7 10 11) (10 20 1) simpleGrading (1 1 1)
         hex (1 2 3 4 7 8 9 10) (10 20 1) simpleGrading (1 1 1) );
boundary
(
    lidA { type wall; faces ((5 11 10 4)); }
    lidB { type wall; faces ((4 10 9 3)); }
    bottom { type wall; faces ((0 1 7 6) (1 2 8 7)); }
    sides { type wall; faces ((0 6 11 5) (2 3 9 8)); }
    frontAndBack { type empty; faces ((0 5 4 1) (1 4 3 2) (6 7 10 11) (7 8 9 10)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application uncoupledKinematicParcelFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-3;
writeControl runTime; writeInterval $END; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      echo "ddtSchemes { default Euler; } gradSchemes { default none; } divSchemes { default none; }"
      echo "laplacianSchemes { default none; } interpolationSchemes { default linear; } snGradSchemes { default none; }"
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; echo "solvers {}"; } > "$c/system/fvSolution"
    { header dictionary thermophysicalProperties
      cat <<'EOF'
thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }
mixture { specie { molWeight 28.9; } thermodynamics { Cv 712; Hf 0; } transport { mu 1.8e-05; Pr 0.7; } }
EOF
    } > "$c/constant/thermophysicalProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 0 0);"; } > "$c/constant/g"
    { header dictionary kinematicCloudProperties
      cat <<EOF
solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    sourceTerms { schemes { } }
    interpolationSchemes { rho cell; U cellPoint; thermo:mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; constantVolume true; }
subModels
{
    particleForces { }
    injectionModels
    {
        model1
        {
            type patchInjection; parcelBasisType fixed; patch bottom; U0 (0 2 0); nParticle 1;
            parcelsPerSecond 200000; flowRateProfile constant 1; massTotal 2000000; SOI 0; duration 0.00001;
            sizeDistribution { type general; generalDistribution { cumulative $cum;
                distribution ((10e-06 0) (30e-06 0.2) (60e-06 0.9) (90e-06 1)); } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0.9; mu 0.09; UrMax $ur; }
    surfaceFilmModel none;
    collisionModel none;
    stochasticCollisionModel none;
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 2 0);"
      echo "boundaryField { lidA { type fixedValue; value uniform (1 0 0); } lidB { type fixedValue; value uniform (3 0 0); }"
      echo "    \"(bottom|sides)\" { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    for f in p:"[1 -1 -2 0 0 0 0]":1e5 T:"[0 0 0 1 0 0 0]":300; do
        IFS=: read -r n d v <<< "$f"
        { header volScalarField "$n"
          echo "dimensions $d; internalField uniform $v;"
          echo "boundaryField { \"(lidA|lidB|bottom|sides)\" { type zeroGradient; } frontAndBack { type empty; } }"
        } > "$c/0/$n"
    done
}

runVela() {
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 3 yes
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && uncoupledKinematicParcelFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    cp -r "$of/$END" "$REF/"
    find "$REF/$END" -maxdepth 1 -type f -delete  # only lagrangian/ and uniform/ are compared
    echo "references written to $REF"
    exit 0
fi

fail=0
c=$WORK/cavity
makeCase "$c" 3 yes
if runVela "$c"; then
    n=$(awk '/Current number of parcels/{v=$NF} END{print v}' "$c/log.run")
    echo "  parcels at $END: $n"
    python3 "$CLOUDS" "$c/$END" "$REF/$END" "$TOL" || fail=1
else
    fail=1
fi
for spec in "2 yes:UrMax 3 -> 2" "3 no:cumulative yes -> no"; do
    args=${spec%%:*}
    what=${spec#*:}
    ctl=$WORK/control_${args// /_}
    # shellcheck disable=SC2086
    makeCase "$ctl" $args
    if runVela "$ctl"; then
        if python3 "$CLOUDS" "$ctl/$END" "$REF/$END" "$TOL" > "$ctl/compare.log" 2>&1; then
            cat "$ctl/compare.log"
            echo "must-fail control ($what) PASSED: the comparison cannot see it"
            fail=1
        else
            echo "must-fail control ($what): FAIL as required"
        fi
    else
        fail=1
    fi
done
[ $fail = 0 ] && echo "v2412 cloud settings validation: PASS" || { echo "v2412 cloud settings validation: FAIL"; exit 1; }
