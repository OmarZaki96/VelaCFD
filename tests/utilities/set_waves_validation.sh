#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela setWaves` (OpenFOAM 13's setWaves) against the fields and log
# OpenFOAM 13 wrote for the same synthetic cases, stored gzipped in
# tests/utilities/data/setWaves (CI has no OpenFOAM 13). The cases come
# from make_wave_cases.py: warped 2-D and 3-D hex meshes cut by Airy,
# Stokes2 (length from the period), Stokes5 and solitary waves, superposed
# and oblique, with a mean-flow drift at t = 0.37, scale and crossScale
# tables, heightAboveWave, the gas fraction (liquid false) read from a
# .orig file, ASCII and binary output, and the boundary conditions the
# OpenFOAM 13 wave tutorials use.
#
# The written fields from `dimensions` on and the log from "Create time" on
# must be identical. Must-fail control: airy2d with the amplitude 0.0700001
# instead of 0.07 must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the reference.
#
# Usage: tests/utilities/set_waves_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_waves_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_waves_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setWaves"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="airy2d stokes3d gas2d"
rm -rf "$WORK/cases"
python3 "$HERE/make_wave_cases.py" "$WORK/cases"

startOf() { sed -n 's/^startTime *\([^;]*\);/\1/p' "$1/system/controlDict"; }
fieldsOf() {  # case -> written field names
    case $1 in
        gas2d) echo "alpha.air U" ;;
        *) echo "alpha.water U" ;;
    esac
}
body() { sed -n '/^dimensions/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v setWaves >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        mkdir -p "$REF/$c"
        (cd "$WORK/cases/$c" && setWaves > log.setWaves 2>&1) || { echo "OpenFOAM failed for $c"; exit 1; }
        logBody < "$WORK/cases/$c/log.setWaves" | gzip -9n > "$REF/$c/log.gz"
        t=$(startOf "$WORK/cases/$c")
        for f in $(fieldsOf "$c"); do body < "$WORK/cases/$c/$t/$f" | gzip -9n > "$REF/$c/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the fields and the log match
    local r=0 t f
    t=$(startOf "$2")
    for f in $(fieldsOf "$1"); do
        if [ ! -f "$2/$t/$f" ]; then echo "  $t/$f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$REF/$1/$f.gz") <(body < "$2/$t/$f"); then
            echo "  $t/$f differs:"; cmp <(gunzip -c "$REF/$1/$f.gz") <(body < "$2/$t/$f") || true
            r=1
        fi
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.setWaves"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.setWaves") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if (cd "$WORK/cases/$c" && "$BUILD/vela" setWaves > log.setWaves 2>&1) && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -3 "$WORK/cases/$c/log.setWaves"; fail=1
    fi
done

echo "== must-fail control (airy2d, amplitude 0.0700001)"
rm -rf "$WORK/control"
python3 "$HERE/make_wave_cases.py" "$WORK/controlcases"
mv "$WORK/controlcases/airy2d" "$WORK/control" && rm -rf "$WORK/controlcases"
python3 - "$WORK/control/constant/waveProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
assert "amplitude   0.07;" in s
open(p, "w").write(s.replace("amplitude   0.07;", "amplitude   0.0700001;", 1))
PY
(cd "$WORK/control" && "$BUILD/vela" setWaves > log.setWaves 2>&1) || { echo "vela failed for the control"; exit 1; }
if compare airy2d "$WORK/control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the changed amplitude"; fail=1
else
    echo "PASS must-fail control"
fi

[ "$fail" = 0 ] && echo "== setWaves validation: PASS" || { echo "== setWaves validation: FAIL"; exit 1; }
