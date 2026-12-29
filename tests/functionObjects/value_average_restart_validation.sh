#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# valueAverage across a restart, against OpenFOAM's own restart (v1912 and
# v2412). Case: the icoFoam cavity, 10 steps of 5 ms, restarted at 0.025.
# A volFieldValue (average of p and U) feeds valueAverage objects:
# approximate window, exact window (v2412), no window, and (v2412) one
# inside a multiFieldValue.
#   v2412 keeps each field's totalTime (an exact window's windowTimes and
#   windowValues too) in uniform/functionObjects/functionObjectProperties
#   and the means among the hashed results, so a restart continues each
#   average. v1912 stores the means but no totalTime: its restart starts
#   every average again (first restarted value = the current value).
#   A vector mean goes through text at writePrecision every step.
# Checks: Vela restarted from OpenFOAM's 0.025 state, and (v2412) Vela
# straight to 0.025 then restarted from its own state, against OpenFOAM's
# restarted .dat files (OpenFOAM v1912/v2412 output, stored in
# tests/functionObjects/data/valueAverageRestart). Tolerance 1e-6
# relative per printed value (7 significant digits printed).
# Must-fail control: v2412 restarted without the state dictionary.
#
# Usage: tests/functionObjects/value_average_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "value_average_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: value_average_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/valueAverageRestart"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1

# compare <ref postProcessing> <vela postProcessing>: every .dat row
cmp_dat() {
    python3 - "$1" "$2" <<'EOF'
import os, re, sys
ref, got = sys.argv[1], sys.argv[2]
num = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
worst, bad, n = 0.0, [], 0
for d, _, files in os.walk(ref):
    for f in files:
        p = os.path.join(d, f)
        rel = os.path.relpath(p, ref)
        q = os.path.join(got, rel)
        if not os.path.isfile(q):
            bad.append('missing ' + rel)
            continue
        A = [num.findall(l) for l in open(p) if l.strip() and not l.startswith('#')]
        B = [num.findall(l) for l in open(q) if l.strip() and not l.startswith('#')]
        if len(A) != len(B) or any(len(x) != len(y) for x, y in zip(A, B)):
            bad.append('layout ' + rel)
            continue
        for x, y in zip(A, B):
            for u, v in zip(x, y):
                u, v = float(u), float(v)
                e = abs(u - v) / max(abs(u), 1e-12)
                n += 1
                if e > worst:
                    worst = e
                if e > 1e-6:
                    bad.append(f'{rel}: {u} vs {v}')
print(f'  {n} values, worst {worst:.2e}')
for b in bad[:10]:
    print('  ' + b)
sys.exit(1 if bad else 0)
EOF
}

# restart <dir> <version> [nostate]: OpenFOAM's 0.025 state, then Vela to 0.05
restart() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/$2-case.tar.gz" -C "$1"
    [ -z "${3:-}" ] || rm -f "$1/case/0.025/uniform/functionObjects/functionObjectProperties"
    (cd "$1/case" && "$VELA" > log.vela 2>&1) || { echo "vela failed ($1)"; tail -20 "$1/case/log.vela"; exit 1; }
}

fail=0
for v in v1912 v2412; do
    echo "== $v restart from OpenFOAM's state"
    restart "$WORK/$v" "$v"
    mkdir -p "$WORK/$v/ref"
    tar -xzf "$REF/$v-restart.tar.gz" -C "$WORK/$v/ref"
    if cmp_dat "$WORK/$v/ref" "$WORK/$v/case/postProcessing"; then echo "PASS $v"; else
        echo "FAIL $v"
        fail=1
    fi
done

echo "== v2412 Vela straight to 0.025, restarted from its own state"
self=$WORK/self
rm -rf "${self:?}"
mkdir -p "$self"
tar -xzf "$REF/v2412-case.tar.gz" -C "$self"
rm -rf "$self/case/0.025"
sed -i 's/^startFrom .*/startFrom       startTime;/; s/^endTime .*/endTime         0.025;/' "$self/case/system/controlDict"
(cd "$self/case" && "$VELA" > log.vela1 2>&1) || { echo "vela failed (self, first run)"; exit 1; }
rm -rf "$self/case/postProcessing"
sed -i 's/^startFrom .*/startFrom       latestTime;/; s/^endTime .*/endTime         0.05;/' "$self/case/system/controlDict"
(cd "$self/case" && "$VELA" > log.vela 2>&1) || { echo "vela failed (self, restart)"; exit 1; }
if cmp_dat "$WORK/v2412/ref" "$self/case/postProcessing"; then echo "PASS v2412 own state"; else
    echo "FAIL v2412 own state"
    fail=1
fi

echo "== must-fail control: v2412 without the state dictionary"
restart "$WORK/nostate" v2412 nostate
if cmp_dat "$WORK/v2412/ref" "$WORK/nostate/case/postProcessing" > "$WORK/nostate.log" 2>&1; then
    cat "$WORK/nostate.log"
    echo "must-fail control PASSED: the averages continue without their state"
    fail=1
else
    echo "PASS must-fail control (no state dictionary)"
fi
exit $fail
