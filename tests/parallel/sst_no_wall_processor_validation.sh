#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# kOmegaSST with an omegaWallFunction wall that only one of two processors
# has: an opposed-jet hydrogen flame (24 x 10 cells, 8 steps) against stored
# cell values of OpenFOAM 13 on 2 processors. The run stopped with an MPI
# error when the processor without wall faces left out an exchange.
#
# Must-fail control: beta1 of the wall function doubled must change omega.
#
# Usage: tests/parallel/sst_no_wall_processor_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sst_no_wall_processor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(mktemp -d "$(cd "$WORK" && pwd)/sst_no_wall_XXXXXX")
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

run() { # run <case>
    mkdir -p "$1"
    tar -xJf "$HERE/data/sstNoWallProcessor.tar.xz" -C "$1" --strip-components=1
    if [ -n "$2" ]; then
        sed -i "$2" "$1/0/omega"
        grep -q "beta1" "$1/0/omega" || { echo "control: nothing changed"; exit 1; }
    fi
    "$BUILD/vela" decomposePar -case "$1" > "$1/log.decomposePar"
    timeout 300 mpirun --allow-run-as-root --oversubscribe -np 2 "$BUILD/vela" -case "$1" -parallel \
        > "$1/log.vela" 2>&1 || { echo "FAILED: the run stopped"; tail -5 "$1/log.vela"; exit 1; }
}

run "$WORK/case" ""
run "$WORK/control" 's/type omegaWallFunction;/type omegaWallFunction; beta1 0.15;/'

python3 -B - "$WORK" <<'EOF'
import re
import sys

TOLERANCE = 1e-9  # relative to the field's range (measured: 1e-10, p with 12 digits)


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
        val = [x for r in (0, 1) for x in internal(f"{case}/processor{r}/1.6e-05/{name}")]
        assert len(val) == len(ref), name
        out[name] = max(abs(a - b) for a, b in zip(val, ref)) / (max(ref) - min(ref))
    return out


bad = False
for name, d in worst(sys.argv[1] + "/case").items():
    print(f"  {name}: {d:.1e} (tolerance {TOLERANCE:.0e})")
    bad |= not d <= TOLERANCE
d = worst(sys.argv[1] + "/control")["omega"]
print(f"  control, beta1 doubled must change omega: {d:.1e}")
bad |= not d > 1e-3
sys.exit("kOmegaSST without wall faces on a processor: FAILED" if bad else 0)
EOF
echo "kOmegaSST without wall faces on a processor: PASSED"
