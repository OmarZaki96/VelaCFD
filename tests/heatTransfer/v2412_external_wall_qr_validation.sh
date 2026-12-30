#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's externalWallHeatFluxTemperature with
# `qr` in a single-region buoyant case, against stored v2412 results.
# v2412 adds the radiative flux qr to the wall's heat balance, relaxed by
# qrRelaxation against the previous value (qrPrevious, written with the
# field and read back on a restart).
#
# The case is data/v2412FvDomExternalFlux/case (coarse hotRadiationRoomFvDOM,
# 3 iterations of buoyantSimpleFoam) with the box wall replaced by
# data/v2412ExternalWallQr/T: mode coefficient, h 5, Ta 400, qr qr,
# qrRelaxation 0.5.
# Stage 1: straight run 0 -> 3 against v2412's (ref/).
# Stage 2: Vela restarts from its own time 2 and runs to 3, against v2412's
# restart from its own time 2 (refr/). OpenFOAM's restart differs from its
# straight run (0.16 K), so the restart has its own reference.
# qr on the walls within 1e-9 of its largest magnitude, G within 1e-9,
# T and U within 1e-7.
# Stage 3 (data/v2412ExternalWallQr/thermocouple: the v2412 thermocouple
# tutorial with a flux wall, q 2000, which never changes T): a restart keeps
# the written wall values until the condition's first update, as OpenFOAM's
# mixed condition does; evaluating them from the written coefficients made
# the walls 2242 K and G 3000x too large. Vela runs 0 -> 0.3 and restarts to
# 0.6, against v2412 doing the same (refTc/, G and T within 1e-9).
# Must-fail controls: qrRelaxation 1, qr none, a restart whose written
# qrPrevious is removed, and a stage-3 restart whose wall values are 310 K.
# Determinism: a second run writes identical bytes.
#
# Usage: tests/heatTransfer/v2412_external_wall_qr_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_external_wall_qr_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_external_wall_qr_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
CASE="$HERE/data/v2412FvDomExternalFlux/case"
DATA="$HERE/data/v2412ExternalWallQr"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

for r in ref refr refTc; do
    rm -rf "${WORK:?}/$r"
    mkdir -p "$WORK/$r"
    for f in qr G T U; do [ -f "$DATA/$r/$f.gz" ] && gunzip -c "$DATA/$r/$f.gz" > "$WORK/$r/$f"; done
done

fresh() {
    rm -rf "${1:?}"
    cp -r "$CASE" "$1"
    cp "$DATA/T" "$1/0/T"
}

run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

# restart <case>: continue from the case's time 2 to 3
restart() {
    rm -rf "${1:?}/3"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$VELA" -strict > log.restart 2>&1) || { tail -20 "$1/log.restart"; return 1; }
}

# compare <time dir> <reference dir>
compare() {
    local ok=0
    python3 "$PATCHES" "$1" "$2" 1e-9 qr || ok=1
    python3 "$FIELDS" "$1" "$2" 1e-9 G || ok=1
    python3 "$FIELDS" "$1" "$2" 1e-7 T@300 U || ok=1
    return $ok
}

fail=0
echo "== straight run against v2412"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c/3" "$WORK/ref" || { echo "FAILED"; fail=1; }
grep -q "qrPrevious" "$c/2/T" || { echo "  qrPrevious not written  FAILED"; fail=1; }

echo "== restart from time 2 against v2412's restart"
rs="$WORK/restart"
rm -rf "${rs:?}"
cp -r "$c" "$rs"
restart "$rs"
compare "$rs/3" "$WORK/refr" || { echo "FAILED"; fail=1; }

echo "== restart of a case that never changes T (wall values kept until the first update)"
tc_run() {
    rm -rf "${1:?}"
    cp -r "$DATA/thermocouple" "$1"
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
    sed -i 's/^endTime .*/endTime         0.6;/; s/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
}
tc_restart() {
    (cd "$1" && "$VELA" -strict > log.restart 2>&1) || { tail -20 "$1/log.restart"; return 1; }
}
tc_compare() {
    python3 "$FIELDS" "$1/0.6" "$WORK/refTc" 1e-9 G T
}
tc="$WORK/thermocouple"
tc_run "$tc"
tc_restart "$tc"
tc_compare "$tc" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for f in qr G T U; do cmp -s "$c/3/$f" "$d/3/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# must_fail label result-dir reference
must_fail() {
    if compare "$2" "$3" > "$WORK/control.log" 2>&1; then
        cat "$WORK/control.log"
        echo "must-fail control ($1) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($1): fails as required"
    fi
}
echo "== must-fail controls"
ctl="$WORK/control"
for edit in "qrRelaxation 1|s/qrRelaxation    0.5;/qrRelaxation    1;/" "qr none|s/qr              qr;/qr              none;/"; do
    fresh "$ctl"
    cp "$ctl/0/T" "$WORK/control.before"
    sed -i "${edit#*|}" "$ctl/0/T"
    cmp -s "$ctl/0/T" "$WORK/control.before" && { echo "must-fail control (${edit%%|*}): the edit changed nothing"; fail=1; continue; }
    run "$ctl" || { echo "must-fail control (${edit%%|*}): the run failed"; fail=1; continue; }
    must_fail "${edit%%|*}" "$ctl/3" "$WORK/ref"
done
rm -rf "${ctl:?}"
cp -r "$c" "$ctl"
python3 - "$ctl/2/T" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
t = re.sub(r'qrPrevious\s+nonuniform List<scalar>\s*\d*\s*\([^)]*\)\s*;', '', s, flags=re.S)
assert t != s, "no qrPrevious entry"
open(p, 'w').write(t)
PY
restart "$ctl"
must_fail "restart without qrPrevious" "$ctl/3" "$WORK/refr"
tcc="$WORK/thermocouple-control"
tc_run "$tcc"
python3 - "$tcc/0.3/T" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("walls")
j = s.index("value", s.index("valueFraction", i) + 13)
k = s.index(";", j) if s[j:j + 40].find("nonuniform") < 0 else s.index(")\n;", j) + 2
t = s[:j] + "value           uniform 310" + s[k:]
assert t != s
open(p, "w").write(t)
PY
tc_restart "$tcc"
if tc_compare "$tcc" > "$WORK/control.log" 2>&1; then
    cat "$WORK/control.log"; echo "must-fail control (wall values 310 K) PASSED: the comparison cannot see it"; fail=1
else
    echo "  must-fail control (wall values 310 K): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 external wall qr validation: PASS"
else
    echo "== v2412 external wall qr validation: FAIL"
    exit 1
fi
