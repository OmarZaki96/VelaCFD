#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's incompressibleFluid/channel395 with 12 x 16 x 8 cells (WALE,
# meanVelocityForce, cyclic in x and z, fieldAverage, uniform, tr and
# multiply), 3 steps on 2 processors against stored cell values of
# OpenFOAM 13 on 2 processors. meanVelocityForce changes the cells without
# updating the processor values the turbulence model then reads, and the
# products of `multiply` have ghost cells.
#
# The same with a restart at t = 0.4 against OpenFOAM 13 restarted there: the
# pressure gradient is read from processorN/0.4/uniform, and the processor
# values of U and U_0 (backward) from their files.
#
# The same restart with CrankNicolson 0.9, which reads ddtCorrDdt0(U) with its
# processor values, also those of the periodic patches (processorCyclic), and with OpenFOAM v2412's pimpleFoam, from the files it
# wrote at t = 0.4: its decomposed start from t = 0 treats split periodic
# patches differently from its serial one (docs/parallel.md).
#
# restartMRF rotates a zone at the lower wall (MRFProperties, MRFnoSlip):
# OpenFOAM 13 then evaluates U before the first step, unlike without a zone,
# and its first nut sees the rotating wall's velocity of the file.
#
# Must-fail control: another Ubar must change U.
#
# Usage: tests/parallel/foundation_channel_parallel_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_channel_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(mktemp -d "$(cd "$WORK" && pwd)/channel_XXXXXX")
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

solve() { # solve <case>
    timeout 300 mpirun --allow-run-as-root --oversubscribe -np 2 "$BUILD/vela" -case "$1" -parallel \
        >> "$1/log.vela" 2>&1 || { echo "FAILED: the run stopped"; tail -5 "$1/log.vela"; exit 1; }
}
run() { # run <case> [sed expression for fvConstraints] [restart time] [ddt scheme] [reference] [overlay]
    mkdir -p "$1"
    tar -xJf "$HERE/data/foundationChannel.tar.xz" -C "$1" --strip-components=1
    if [ -n "$2" ]; then sed -i "$2" "$1/system/fvConstraints"; fi
    if [ -n "$6" ]; then cp -r "$1/$6"/* "$1"; rm "$1"/constant/{momentumTransport,physicalProperties} "$1"/system/{fvConstraints,functions}; fi
    if [ "$5" = reference_restart_MRF ]; then
        cp -r "$1"/mrf/* "$1"
        sed -i '0,/noSlip/s/noSlip/MRFnoSlip/' "$1/0/U"
        "$BUILD/vela" createZones -case "$1" > "$1/log.createZones"
    fi
    if [ -n "$4" ]; then sed -i "s/default  *backward;/default $4;/" "$1/system/fvSchemes"; fi
    "$BUILD/vela" decomposePar -case "$1" > "$1/log.decomposePar"
    if [ -d "$1/files" ]; then
        cp -r "$1"/files/processor* "$1"
        mv "$1/$5" "$1/reference"
    fi
    if [ -n "$3" ]; then
        sed -i "s/^endTime .*/endTime $3;/; s/^startFrom .*/startFrom latestTime;/" "$1/system/controlDict"
        solve "$1"
        sed -i 's/^endTime .*/endTime 0.6;/' "$1/system/controlDict"
        mv "$1/${5:-reference_restart}" "$1/reference"
    fi
    solve "$1"
}

run "$WORK/case"
run "$WORK/restart" "" 0.4
run "$WORK/restartCN" "" 0.4 "CrankNicolson 0.9" reference_restart_CN
grep -q CrankNicolson "$WORK/restartCN/system/fvSchemes"
run "$WORK/restartMRF" "" 0.4 "" reference_restart_MRF
run "$WORK/restartV2412" "" "" "" reference_v2412 v2412
run "$WORK/control" 's/0\.1335/0.1345/'
grep -q "0.1345" "$WORK/control/system/fvConstraints"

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
        val = [x for r in (0, 1) for x in internal(f"{case}/processor{r}/0.6/{name}")]
        assert len(val) == len(ref), name
        out[name] = max(abs(a - b) for a, b in zip(val, ref)) / (max(ref) - min(ref))
    return out


bad = False
for case in ("case", "restart", "restartCN", "restartMRF", "restartV2412"):
    for name, d in worst(f"{sys.argv[1]}/{case}").items():
        print(f"  {case} {name}: {d:.1e} (tolerance {TOLERANCE:.0e})")
        bad |= not d <= TOLERANCE
d = worst(sys.argv[1] + "/control")["U"]
print(f"  control, another Ubar must change U: {d:.1e}")
bad |= not d > 1e-3
sys.exit("OpenFOAM 13 channel on 2 processors: FAILED" if bad else 0)
EOF
echo "OpenFOAM 13 channel on 2 processors: PASSED"
