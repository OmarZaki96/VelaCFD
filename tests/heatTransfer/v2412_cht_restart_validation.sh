#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a v2412 chtMultiRegionFoam restart of a closed fluid
# region, against stored OpenFOAM v2412 results.
#
# chtMultiRegionFoam's createFluidFields.H (v1912 and v2412) only sets the
# reference cell: unlike buoyantPimpleFoam it does not move p to pRefValue at
# start-up, so a restart from a time where p(pRefCell) != pRefValue keeps the
# file's p level.
#
# The case (data/v2412ChtRestart/case.tar.gz) is the hotRoom tutorial as a
# one-region chtMultiRegionFoam case (10x5x10 cells, every wall
# fixedFluxPressure, so p_rgh needs a reference), started from t = 10, where
# p(pRefCell) = 100147.3 Pa against pRefValue 1e5; 5 steps to t = 20.
# T, U, p and p_rgh must agree within 1e-7 of their largest magnitude
# (T relative to 300 K).
# Must-fail control: the start p moved to the reference level (what VelaCFD
# did before: U was 2e-2 off).
# Determinism: a second run writes identical bytes.
#
# Stage bwd: ddt backward, restarted at t = 14 from v2412's own backward run
# (data/v2412ChtRestart/backward14.tar.gz, with U_0, phi_0, rho_0, ...) to
# t = 20. v2412 takes U_0 as U's old-old level, and creates rho (NO_READ)
# and K (0.5|U|^2, no createK.H) without old levels: rho_0 is not read, K's
# old level is made at its first use. Must-fail control: the start without
# the _0 files (what VelaCFD did before: T 2e-2 off).
#
# Stage extwall (data/v2412ChtRestart/extwall.tar.gz, v2412 banner): the
# same room with externalWallHeatFluxTemperature on the ceiling (mode
# coefficient, relaxation 0.5) and the side walls (mode power), restarted
# at t = 14 from what OpenFOAM v2412 wrote there. v2412 starts a restart
# from the written refValue/refGradient/valueFraction, which its
# relaxation blends with, and writes Q, h and Ta as Function1s
# ("constant 10"). Compared with v2412's restart to t = 20 at 1e-7.
# Must-fail control: the ceiling's written coefficients removed (a fresh
# start; VelaCFD ignored them before: T 1.3e-3 off).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_cht_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_cht_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_cht_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ChtRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
END=20
FILES="U T p p_rgh"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$DATA/case.tar.gz" -C "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in $FILES; do gzip -9nc "$c/$END/air/$f" > "$DATA/ref/$f.gz"; done
    c="$WORK/reference-extwall"
    rm -rf "${c:?}"
    mkdir -p "$c"
    tar xzf "$DATA/extwall.tar.gz" -C "$c"
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref-extwall"
    mkdir -p "$DATA/ref-extwall"
    for f in $FILES; do gzip -9nc "$c/$END/air/$f" > "$DATA/ref-extwall/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
for f in $FILES; do gunzip -c "$DATA/ref/$f.gz" > "$WORK/ref/$f"; done

run() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {
    python3 "$FIELDS" "$1/$END/air" "$WORK/ref" 1e-7 T@300 U p p_rgh
}

fail=0
echo "== v2412 chtMultiRegionFoam restart of a closed room, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for f in $FILES; do cmp -s "$c/$END/air/$f" "$d/$END/air/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl"
# Every value of the start p moved by pRefValue - p(pRefCell = 0).
python3 - "$ctl/10/air/p" <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
first = float(re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(\s*([-0-9.eE+]+)", s).group(1))
shift = 1e5 - first
s = re.sub(r"(?m)^-?[0-9]+\.[0-9eE.+-]*$", lambda m: repr(float(m.group(0)) + shift), s)
open(p, "w").write(s)
PYEOF
run "$ctl" || { echo "must-fail control: the run failed"; fail=1; }
if [ $fail = 0 ]; then
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control (start p at the reference level): fails as required"
    fi
fi

echo "== extwall: externalWallHeatFluxTemperature restart (relaxation, power), against stored OpenFOAM v2412 results"
rm -rf "${WORK:?}/ref-extwall"
mkdir -p "$WORK/ref-extwall"
for f in $FILES; do gunzip -c "$DATA/ref-extwall/$f.gz" > "$WORK/ref-extwall/$f"; done
freshExt() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$DATA/extwall.tar.gz" -C "$1"
}
compareExt() {
    python3 "$FIELDS" "$1/$END/air" "$WORK/ref-extwall" 1e-7 T@300 U p p_rgh
}
e="$WORK/extwall"
freshExt "$e"
run "$e"
compareExt "$e" || { echo "FAILED"; fail=1; }
ectl="$WORK/extwall-control"
freshExt "$ectl"
python3 - "$ectl/14/air/T" <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
b = re.search(r"    ceiling\n    \{.*?\n    \}", s, re.S).group(0)
c = re.sub(r"        (refValue|refGradient|valueFraction)\s+(uniform [^;]*;|nonuniform List<scalar>\s*\d*\s*\([^)]*\)\s*;)\n",
           "", b, flags=re.S)
assert c != b
open(p, "w").write(s.replace(b, c))
PYEOF
run "$ectl" || { echo "extwall control: the run failed"; fail=1; }
if compareExt "$ectl" > "$ectl/compare.log" 2>&1; then
    cat "$ectl/compare.log"
    echo "extwall must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  extwall must-fail control (written coefficients removed): fails as required"
fi

echo "== backward restart from v2412's t = 14 (U_0 read, rho_0 not)"
bwd() {
    fresh "$1"
    sed -i 's/default *Euler;/default backward;/' "$1/system/air/fvSchemes"
    rm -rf "${1:?}/10"
    tar xzf "$DATA/backward14.tar.gz" -C "$1"
}
rm -rf "${WORK:?}/refBwd"
mkdir -p "$WORK/refBwd"
for f in $FILES; do gunzip -c "$DATA/ref/bwd/$f.gz" > "$WORK/refBwd/$f"; done
b="$WORK/bwd"
bwd "$b"
run "$b"
python3 "$FIELDS" "$b/$END/air" "$WORK/refBwd" 1e-7 T@300 U p p_rgh || { echo "FAILED"; fail=1; }
b0="$WORK/bwdControl"
bwd "$b0"
rm "$b0/14/air/"*_0
run "$b0"
if python3 "$FIELDS" "$b0/$END/air" "$WORK/refBwd" 1e-7 T@300 U p p_rgh > "$b0/compare.log" 2>&1; then
    cat "$b0/compare.log"
    echo "must-fail control PASSED: the comparison cannot see U_0"
    fail=1
else
    echo "  must-fail control (no _0 files): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 chtMultiRegionFoam restart validation: PASS"
else
    echo "== v2412 chtMultiRegionFoam restart validation: FAIL"
    exit 1
fi
