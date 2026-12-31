#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of kinematicParcelFoam's write-time cloud output in a
# user's own OpenFOAM v2412 case: a 2-D step duct (blockMesh), a kinematic
# cloud injected at the inlet (patchInjection, normal sizes), gravity,
# rebound walls and an escape outlet, laminar carrier, tight solvers.
# VelaCFD used to evolve kinematicParcelFoam's cloud as if no step were a
# write time, so the cloud functions wrote nothing (particlePostProcessing
# files) and the WeberNumber field We was missing.
# Compared with OpenFOAM v2412's run (stored in
# tests/lagrangian/data/kinematicParcelWrite2412/reference):
#   postProcessing/lagrangian/kinematicCloud/outletHits/<t>/{walls,outlet}.dat
#   at 0.15 and 0.3, every number to 1e-9 relative (header lines exactly);
#   0.3/lagrangian/kinematicCloud/We to 1e-9.
# Second check: v1912's patchPostProcessing in this v2412 case must stop,
# as OpenFOAM v2412 does ("Unknown cloudFunctionObject type").
# Must-fail control: the same comparison with the walls hits of 0.15 in
# place of those of 0.3 must FAIL.
#
# Usage: tests/lagrangian/kinematic_parcel_write_v2412_validation.sh <build-dir> [work-dir]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: $0 <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/kinematicParcelWrite2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FAILED=""

unpack() { rm -rf "${1:?}"; mkdir -p "$1"; tar -xzf "$REF/case.tar.gz" -C "$1"; }

compare() { # <reference file> <file>
    python3 - "$1" "$2" <<'PY'
import gzip, re, sys
ref, out = sys.argv[1], sys.argv[2]
op = gzip.open if ref.endswith(".gz") else open
a = op(ref, "rt").read().splitlines()
try:
    b = open(out).read().splitlines()
except OSError:
    print(f"   {out}: missing"); sys.exit(1)
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
if len(a) != len(b):
    print(f"   {out}: {len(b)} lines, OpenFOAM {len(a)}"); sys.exit(1)
worst = 0.0
for x, y in zip(a, b):
    if x.startswith("#") or y.startswith("#"):
        if x != y:
            print(f"   {out}: header differs"); sys.exit(1)
        continue
    u, v = num.findall(x), num.findall(y)
    if len(u) != len(v) or num.sub("", x).split() != num.sub("", y).split():
        print(f"   {out}: line layout differs"); sys.exit(1)
    for p, q in zip(u, v):
        p, q = float(p), float(q)
        worst = max(worst, abs(p - q) / max(abs(p), 1e-12))
print(f"   {out.split('/')[-1]}: worst rel {worst:.2e}")
sys.exit(0 if worst <= 1e-9 else 1)
PY
}

run() { # <dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.bm 2>&1 &&
        OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact "$BUILD/vela" > log.run 2>&1)
}

echo "== kinematicParcelFoam in a v2412 step duct: write-time cloud output"
unpack "$WORK/case"
if run "$WORK/case"; then
    P="$WORK/case/postProcessing/lagrangian/kinematicCloud/outletHits"
    for t in 0.15 0.3; do
        for f in walls outlet; do
            compare "$REF/reference/$t/$f.dat.gz" "$P/$t/$f.dat" || FAILED="$FAILED $t/$f"
        done
    done
    # We: a list of scalars, compared as numbers past the header.
    python3 - "$REF/reference/We.gz" "$WORK/case/0.3/lagrangian/kinematicCloud/We" <<'PY' || FAILED="$FAILED We"
import gzip, re, sys
def vals(s):
    s = s[s.index("\n}", s.index("FoamFile")) + 2:]
    m = re.search(r"(\d+)\s*\(", s)
    return [float(v) for v in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", s[m.end():s.rindex(")")])]
a = vals(gzip.open(sys.argv[1], "rt").read())
try:
    b = vals(open(sys.argv[2]).read())
except OSError:
    print("   We: missing"); sys.exit(1)
if len(a) != len(b):
    print(f"   We: {len(b)} values, OpenFOAM {len(a)}"); sys.exit(1)
e = max(abs(x - y) for x, y in zip(a, b)) / max(abs(x) for x in a)
print(f"   We: rel {e:.2e}")
sys.exit(0 if e <= 1e-9 else 1)
PY
    echo "-- control: the 0.15 wall hits against 0.3's (must FAIL)"
    if compare "$REF/reference/0.3/walls.dat.gz" "$P/0.15/walls.dat" > /dev/null 2>&1; then
        echo "   control passed"; FAILED="$FAILED control"
    else
        echo "   control: FAILED as it must"
    fi
else
    echo "   vela failed:"; tail -n 5 "$WORK/case/log.run"; FAILED="$FAILED run"
fi

echo "== v1912's patchPostProcessing in a v2412 case must stop"
unpack "$WORK/old"
sed -i 's/type            particlePostProcessing;/type            patchPostProcessing;/' "$WORK/old/constant/kinematicCloudProperties"
if run "$WORK/old"; then
    echo "   VelaCFD ran it"; FAILED="$FAILED patchPostProcessing"
elif grep -q "Unknown cloudFunctionObject type patchPostProcessing" "$WORK/old/log.run"; then
    echo "   stopped: $(grep -m1 -o 'Unknown cloudFunctionObject type patchPostProcessing' "$WORK/old/log.run")"
else
    echo "   stopped for another reason:"; tail -n 3 "$WORK/old/log.run"; FAILED="$FAILED patchPostProcessing"
fi

if [ -n "$FAILED" ]; then echo "FAILED:$FAILED"; exit 1; fi
echo "PASS"
