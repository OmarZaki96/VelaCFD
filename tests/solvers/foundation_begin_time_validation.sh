#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13/14 beginTime: Time::writeTimeDict writes it first in every
# <time>/uniform/time, and a restart reads it back (controlDict's beginTime
# wins, else uniform/time's, else the start time). runTime writes count from
# it, so a run restarted from a time off the write grid keeps the first run's
# schedule. A laminar OpenFOAM 13 cavity runs to 0.03 (deltaT 0.01, every 3
# steps), then restarts from 0.03 with runTime writes every 0.02 to 0.09:
#   - "restart": writes at 0.04, 0.06 and 0.08, as OpenFOAM 13 (not 0.05,
#     0.07, 0.09), and 0.08/uniform/time byte-identical (below the banner)
#     to OpenFOAM 13's (beginTime, the value at 18 digits, blank lines),
#   - "controlDict": beginTime 0.01 in controlDict: writes at 0.05, 0.07, 0.09,
#   - must-fail control: beginTime removed from 0.03/uniform/time: the run
#     writes at 0.05, 0.07, 0.09 and fails the "restart" check.
#
# Usage: tests/solvers/foundation_begin_time_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_begin_time_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: foundation_begin_time_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA=$(cd "$(dirname "$0")/data/foundationBeginTime" && pwd)

header() {  # class object
    printf 'FoamFile\n{\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
field() {  # file class dims internal lid walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    movingWall { %s }\n    fixedWalls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 6 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      printf 'solver incompressibleFluid;\nstartFrom startTime; startTime 0; stopAt endTime; endTime 0.03;\n'
      printf 'deltaT 0.01; writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 12;\n'
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'type fixedValue; value uniform (1 0 0);' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' 'type zeroGradient;'
}

restartDict() {  # dir: restart from latestTime with runTime writes every 0.02 to 0.09
    sed -i 's/startFrom startTime;/startFrom latestTime;/; s/endTime 0.03;/endTime 0.09;/;
            s/writeControl timeStep; writeInterval 3;/writeControl runTime; writeInterval 0.02;/' "$1/system/controlDict"
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

times() {  # dir -> the time directories after 0.03, space separated
    (cd "$1" && ls -d 0.0[4-9]* 2>/dev/null | sort -g | tr '\n' ' ')
}

fail=0
setUp "$WORK/first"
(cd "$WORK/first" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$WORK/first/log.blockMesh"; exit 1; }
runVela "$WORK/first"
if ! grep -q '^beginTime       0;$' "$WORK/first/0.03/uniform/time"; then
    cat "$WORK/first/0.03/uniform/time"; echo "FAIL first run: 0.03/uniform/time has no beginTime 0"; fail=1
fi

check() {  # name dir expected-times [reference-file]
    local got
    got=$(times "$2")
    if [ "$got" != "$3" ]; then
        echo "FAIL $1: wrote at $got (OpenFOAM 13: $3)"; return 1
    fi
    if [ -n "$4" ] && ! cmp -s <(sed -n '/^FoamFile/,$p' "$2/0.08/uniform/time") "$4"; then
        diff <(sed -n '/^FoamFile/,$p' "$2/0.08/uniform/time") "$4" || true
        echo "FAIL $1: 0.08/uniform/time differs from OpenFOAM 13's"; return 1
    fi
    echo "PASS $1 (writes at $got)"
}

rm -rf "$WORK/restart"; cp -r "$WORK/first" "$WORK/restart"; restartDict "$WORK/restart"; runVela "$WORK/restart"
check "restart from 0.03 off the write grid" "$WORK/restart" "0.04 0.06 0.08 " "$DATA/time.0.08" || fail=1

rm -rf "$WORK/controlDict"; cp -r "$WORK/first" "$WORK/controlDict"; restartDict "$WORK/controlDict"
sed -i 's/^solver incompressibleFluid;/solver incompressibleFluid;\nbeginTime 0.01;/' "$WORK/controlDict/system/controlDict"
runVela "$WORK/controlDict"
check "controlDict beginTime 0.01" "$WORK/controlDict" "0.05 0.07 0.09 " || fail=1

rm -rf "$WORK/control"; cp -r "$WORK/first" "$WORK/control"; restartDict "$WORK/control"
sed -i '/^beginTime/d' "$WORK/control/0.03/uniform/time"
runVela "$WORK/control"
if check "control" "$WORK/control" "0.04 0.06 0.08 " > /dev/null; then
    echo "FAIL must-fail control (no beginTime in 0.03/uniform/time): still passes"; fail=1
else
    echo "PASS must-fail control (no beginTime in 0.03/uniform/time: writes at $(times "$WORK/control"))"
fi

[ "$fail" = 0 ] && echo "== foundation beginTime validation: PASS" ||
    { echo "== foundation beginTime validation: FAIL"; exit 1; }
