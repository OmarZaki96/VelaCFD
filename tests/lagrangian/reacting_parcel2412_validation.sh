#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's hPolynomial thermo on the v2412
# parcelInBox tutorial (one 100 um water droplet at 350 K evaporating in air
# at 473 K, one-way coupled), against stored v2412 results of 3 steps:
# v2412 offsets the hPolynomial enthalpy to Href (default 0) at Tref
# (default Tstd), no longer to Hf, so the carrier's absolute enthalpy Ha
# leaves out the heat of formation. The liquidEvaporation
# enthalpyDifference transfer dh = Ha(vapour) - h(liquid) is therefore
# about 6 times v1912's (the droplet is 316 K after one step, v1912 342 K).
# The droplet's T and d are compared to 1e-7 after steps 1 and 3 (step 1 is
# exact; the carrier at rest has velocity round-off of 1e-10 m/s, which the
# droplet's Reynolds number sees).
# Must-fail control: the droplet's T0 350 -> 350.5.
#
# Usage: tests/lagrangian/reacting_parcel2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "reacting_parcel2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_parcel2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/reactingParcel2412"
TOL=1e-7
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

unpack() {  # dir
    rm -rf "$1"; mkdir -p "$1"
    (cd "$DATA/input" && find . -name '*.gz' | sed 's|^\./||') | while read -r f; do
        mkdir -p "$1/$(dirname "$f")"
        gunzip -c "$DATA/input/$f" > "$1/${f%.gz}"
    done
}

# compare <dir>: 0 when the droplet's T and d match the stored ones
compare() {
    python3 - "$1" "$DATA/ref" "$TOL" <<'PY'
import gzip, os, re, sys
case, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def values(text):
    body = text[text.index("}", text.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", body)
    n = int(m.group(1))
    v = [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", body[m.end():])][:n]
    return v
worst = 0.0
for t in ("0.001", "0.003"):
    for f in ("T", "d"):
        a = values(gzip.open(os.path.join(ref, t, f + ".gz"), "rt").read())
        p = os.path.join(case, t, "lagrangian", "reactingCloud1", f)
        if not os.path.exists(p):
            sys.exit("missing " + p)
        b = values(open(p).read())
        if len(a) != len(b):
            sys.exit("%s %s: %d vs %d parcels" % (t, f, len(a), len(b)))
        for x, y in zip(a, b):
            r = abs(x - y) / max(abs(x), 1e-300)
            worst = max(worst, r)
            print("  %s %-2s v2412 %.15g vela %.15g rel %.3e" % (t, f, x, y, r))
print("worst relative difference %.3e (tolerance %g)" % (worst, tol))
sys.exit(0 if worst <= tol else 1)
PY
}

run() {  # dir
    (cd "$1" && "$BUILD/vela" -case . > log.vela 2>&1) || { echo "FAIL: vela did not run in $1"; tail -20 "$1/log.vela"; return 1; }
}

status=0
unpack "$WORK/parcelInBox"
run "$WORK/parcelInBox"
if compare "$WORK/parcelInBox"; then echo "PASS: parcelInBox"; else echo "FAIL: parcelInBox"; status=1; fi
unpack "$WORK/control"
sed -i 's/T0  *350;/T0 350.5;/' "$WORK/control/constant/reactingCloud1Properties"
run "$WORK/control"
if compare "$WORK/control" > "$WORK/control.cmp" 2>&1; then
    echo "FAIL: control matched the reference (gate cannot detect a change)"
    status=1
else
    echo "PASS: control differs"
fi
exit $status
