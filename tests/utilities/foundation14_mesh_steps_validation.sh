#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 14's forms in the mesh and utility steps of its tutorials, on a
# synthetic case (make_foundation14_mesh_steps_case.py), against the files
# OpenFOAM 14 wrote (stored gzipped in tests/utilities/data/
# foundation14MeshSteps; CI has no OpenFOAM 14):
#  - blockMesh: points at full precision;
#  - mirrorMesh with a plane given by point and normal (no planeType);
#  - splitMeshRegions -cellZones "<zones>" -defaultRegion <name>: one region
#    per listed zone, in list order, then the rest; the Foundation's
#    mappedWall interfaces; cellToRegion as an internal field;
#  - decomposePar with the method's coefficients in a sub-dictionary, the
#    waveAlpha/waveVelocity field functions and patches evaluated, a
#    pressureInletOutletVelocity without a value (with and without a
#    tangentialVelocity), processor patches without a group and the
#    processor files at OpenFOAM 14's precision.
#  - blockMesh's sweep faces (make_foundation14_mesh_steps_case.py's
#    sweep case: two quarter tori, one in the transposed layout, and a
#    cube-to-ball block; vertices from #calc values, full and through #neg):
#    the topology files identical, the points within 1e-12 (VelaCFD's own
#    construction rounds differently).
# Must-fail controls: a wave amplitude 1% larger must FAIL; a sweep
# rotation fraction 0.5 for 1 must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation14_mesh_steps_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_mesh_steps_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_mesh_steps_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundation14MeshSteps"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

steps() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/blockMesh" constant/polyMesh
    rm -rf "$c-mirror" "$c-split"
    cp -r "$c" "$c-mirror"
    (cd "$c-mirror" && "${V[@]}" mirrorMesh -overwrite > log.mirrorMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$c-mirror" "$o/mirrorMesh" constant/polyMesh
    cp -r "$c" "$c-split"
    rm -rf "${c:?}-split/0"
    mkdir "$c-split/0"
    (cd "$c-split" && "${V[@]}" splitMeshRegions -cellZones "zoneB zoneA" -defaultRegion rest > log.split 2>&1)
    python3 "$HERE/case_bundle.py" "$c-split" "$o/splitMeshRegions" constant/zoneA/polyMesh \
        constant/zoneB/polyMesh constant/rest/polyMesh constant/cellToRegion 0/cellToRegion
    (cd "$c" && "${V[@]}" decomposePar > log.decomposePar 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decomposePar" processor0 processor1
}
STEPS="blockMesh mirrorMesh splitMeshRegions decomposePar"
makeSweep() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.sweep('$1')"; }
sweepMesh() {  # case dir, out dir
    mkdir -p "$2"; (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$1" "$2/sweep" constant/polyMesh
}

rm -rf "$WORK/case"
python3 "$HERE/make_foundation14_mesh_steps_case.py" "$WORK/case"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    steps "$WORK/case" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    rm -rf "$WORK/sweep"; makeSweep "$WORK/sweep"; sweepMesh "$WORK/sweep" "$WORK/out"
    gzip -9n -c "$WORK/out/sweep" > "$REF/sweep.gz"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 14's"; r=1
        fi
    done
    return $r
}

compareSweep() {  # bundle -> 0 when topology identical, points within 1e-12
    python3 - "$REF/sweep.gz" "$1" <<'PY'
import gzip, re, sys
def files(text):
    out, name = {}, None
    for line in text.splitlines(keepends=True):
        if line.startswith("=== "):
            name = line[4:].strip(); out[name] = []
        elif name:
            out[name].append(line)
    return {k: "".join(v) for k, v in out.items()}
a = files(gzip.open(sys.argv[1], "rt").read()); b = files(open(sys.argv[2]).read())
ok = sorted(a) == sorted(b)
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
for k in sorted(a):
    if k not in b: continue
    if k.endswith("/points"):
        x = [float(v) for v in num.findall(a[k].split("\n(", 1)[1])]
        y = [float(v) for v in num.findall(b[k].split("\n(", 1)[1])]
        d = max(abs(p - q) for p, q in zip(x, y)) if len(x) == len(y) else float("inf")
        print(f"  sweep points: max |diff| {d:.2e}"); ok &= d <= 1e-12
    elif "polyMesh/" in k and a[k] != b[k]:
        print(f"  sweep {k} differs"); ok = False
sys.exit(0 if ok else 1)
PY
}

fail=0
steps "$WORK/case" "$WORK/out" || { echo "vela failed"; tail -5 "$WORK"/case*/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS"; else echo "FAIL"; fail=1; fi
rm -rf "$WORK/sweep"; makeSweep "$WORK/sweep"
sweepMesh "$WORK/sweep" "$WORK/out" || { echo "vela blockMesh failed on the sweep case"; tail -5 "$WORK/sweep/log.blockMesh"; exit 1; }
if compareSweep "$WORK/out/sweep"; then echo "PASS sweep faces"; else echo "FAIL sweep faces"; fail=1; fi
echo "== must-fail control (sweep rotation fraction 0.5 for 1)"
rm -rf "$WORK/sweepControl"; makeSweep "$WORK/sweepControl"
sed -i 's/sweep (16 17 21 20) 1/sweep (16 17 21 20) 0.5/' "$WORK/sweepControl/system/blockMeshDict"
sweepMesh "$WORK/sweepControl" "$WORK/out-control" > /dev/null 2>&1 || true
if compareSweep "$WORK/out-control/sweep" > /dev/null 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the rotation"; fail=1
else
    echo "PASS must-fail control (sweep)"
fi

echo "== must-fail control (wave amplitude 1% larger)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation14_mesh_steps_case.py" "$WORK/control"
sed -i 's/amplitude 0.7;/amplitude 0.707;/' "$WORK/control/constant/waveProperties"
steps "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the wave"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundation14MeshSteps validation: PASS"; else echo "== foundation14MeshSteps validation: FAIL"; exit 1; fi
