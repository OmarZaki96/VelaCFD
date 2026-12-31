#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# maxwellSlipU (thermal creep, curvature) and smoluchowskiJumpT on a wall that
# only one of two processors has: a small supersonic channel (OpenFOAM 13
# shockFluid, local time stepping, 4 iterations) against stored cell values of
# OpenFOAM 13 on 2 processors. The run stopped with an MPI error when the
# processor without wall faces left out the gradient of T.
#
# Must-fail control: another accommodation coefficient must change U.
#
# Usage: tests/parallel/slip_no_wall_processor_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: slip_no_wall_processor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(mktemp -d "$(cd "$WORK" && pwd)/slip_XXXXXX")
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

run() { # run <case> [sed expression for 0/U]
    mkdir -p "$1"
    tar -xJf "$HERE/data/slipNoWallProcessor.tar.xz" -C "$1" --strip-components=1
    if [ -n "$2" ]; then sed -i "$2" "$1/0/U"; fi
    "$BUILD/vela" decomposePar -case "$1" > "$1/log.decomposePar"
    timeout 300 mpirun --allow-run-as-root --oversubscribe -np 2 "$BUILD/vela" -case "$1" -parallel \
        > "$1/log.vela" 2>&1 || { echo "FAILED: the run stopped"; tail -5 "$1/log.vela"; exit 1; }
}

run "$WORK/case"
run "$WORK/control" 's/accommodationCoeff 0.85/accommodationCoeff 0.4/'
grep -q "Coeff 0.4;" "$WORK/control/0/U"

python3 -B - "$WORK" <<'EOF'
import sys

TOLERANCE = 1e-9  # relative to the field's range


def internal(path):
    s = open(path).read()
    body = s[s.index("internalField"):s.index("boundaryField")]
    return [float(x) for x in body[body.index("(") + 1:body.rindex(")")].replace("(", " ").replace(")", " ").split()]


def worst(case):
    out = {}
    for line in open(f"{case}/reference"):
        if line.startswith("#"):
            continue
        name, _, *ref = line.split()
        ref = [float(x) for x in ref]
        val = [x for r in (0, 1) for x in internal(f"{case}/processor{r}/4/{name}")]
        assert len(val) == len(ref), name
        out[name] = max(abs(a - b) for a, b in zip(val, ref)) / (max(ref) - min(ref))
    return out


bad = False
for name, d in worst(sys.argv[1] + "/case").items():
    print(f"  {name}: {d:.1e} (tolerance {TOLERANCE:.0e})")
    bad |= not d <= TOLERANCE
d = worst(sys.argv[1] + "/control")["U"]
print(f"  control, another accommodation coefficient must change U: {d:.1e}")
bad |= not d > 1000 * TOLERANCE
sys.exit("slip wall on one of 2 processors: FAILED" if bad else 0)
EOF
echo "slip wall on one of 2 processors: PASSED"
