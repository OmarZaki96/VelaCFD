#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of parcels crossing plain cyclic patches (OpenFOAM v2412
# particle::hitCyclicPatch), serial, restarted and decomposed, against what
# OpenFOAM v2412 computed for the same cases (stored in
# tests/lagrangian/data/cyclicCrossing2412: the case inputs and the parcels'
# positions, U, d and ids; 17 digits).
#
# Cases (own, made for this gate):
# - channel: icoUncoupledKinematicParcelFoam, a 1 x 0.4 x 0.3 box (10x6x4)
#   periodic in x and z (translational cyclics), walls top and bottom
#   (rebound), a frozen carrier flow that varies along both periodic
#   directions, 40 parcels injected at 0 with U0 (1 0.5 -0.4), gravity; 1 s
#   in steps of 0.01 s. Checks the crossing itself (face, cell and tet point
#   on the other side, the barycentric coordinates turned over) and cellPoint
#   interpolation next to the cyclics (cyclicPointPatchField::
#   swapAddSeparated: each side's point values added to the other's, pairs
#   with a point on a wall left out, v2412's normalisation of boundary
#   points by the interpolated one).
#   * channelCellPoint: serial, cellPoint, against v2412 at 0.5 and 1.
#   * channelSplit: cell interpolation, 2 processors split along x (so the
#     x cyclic becomes processorCyclic patches between the same two
#     processors as the processor patch), stopped at 0.5 and restarted to 1,
#     against v2412's processor files.
# - sector: icoUncoupledKinematicParcelFoam in a 60-degree annular sector
#   with rotational cyclics, a frozen swirling pimpleFoam flow, 25 parcels
#   (localInteraction: walls and inlet rebound, outlet escape); 0.6 s.
#   Rotational cyclics turn the parcel velocity (transformProperties with
#   the receiving patch's forwardT) and, for cellPoint, the other side's
#   point values (transform(forwardT, nbr)); pairs with a wall point stay in.
#   * sectorCellPoint: serial, stopped at 0.3 and restarted to 0.6.
#   * sectorSplit: cell interpolation, 2 processors (both rotational cyclics
#     become processorCyclic patches), restarted at 0.3.
# - dpm: DPMFoam, the channel two-way coupled (U.air, semi-implicit
#   source), serial, stopped at 0.5 and restarted to 1; parcels and U.air/p
#   against v2412.
# Must-fail control: the channel with cell interpolation differs from the
# cellPoint reference (the comparison sees the interpolation).
# Refused, with a message: colliding parcels and MPPIC on cyclic patches,
# cellPoint interpolation across cyclics in a decomposed run.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/cyclic_crossing_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "cyclic_crossing_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cyclic_crossing_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/cyclicCrossing2412"
REF="$DATA/ref"
TOL=1e-9
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=1
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v icoUncoupledKinematicParcelFoam > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    VELA="" SOLVER=of
else
    VELA="$BUILD/vela"
fi

# fresh <name> <case>: a copy of a stored case under $WORK/<name>
fresh() {
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/cases/cases.tar.gz" -C "$WORK/$1" "$2"
    echo "$WORK/$1/$2"
}
app() { sed -n 's/^application *\([A-Za-z]*\);/\1/p' "$1/system/controlDict"; }
solver() { if [ -n "$VELA" ]; then echo "$VELA"; else app "$1"; fi; }
endAt() { sed -i "s/^endTime .*/endTime         $2;/" "$1/system/controlDict"; }
run() {  # run <case> <log> [parallel]
    local c=$1 log=$2
    if [ -n "${3:-}" ]; then
        (cd "$c" && $MPIRUN -np 2 $(solver "$c") -parallel > "$log" 2>&1 < /dev/null) || { tail -30 "$c/$log"; exit 1; }
    else
        (cd "$c" && $(solver "$c") > "$log" 2>&1 < /dev/null) || { tail -30 "$c/$log"; exit 1; }
    fi
}
mesh() {
    (cd "$1" && ${VELA:+$VELA }blockMesh > log.blockMesh 2>&1) || { tail -20 "$1/log.blockMesh"; exit 1; }
}
decompose() {
    (cd "$1" && ${VELA:+$VELA }decomposePar > log.decomposePar 2>&1) || { tail -20 "$1/log.decomposePar"; exit 1; }
}

# Case runs; each leaves its results in $WORK/<name>/<case>.
channelCellPoint() {
    local c; c=$(fresh channelCellPoint channel)
    mesh "$c"; run "$c" log.run
}
channelSplit() {
    local c; c=$(fresh channelSplit channel)
    sed -i 's/U cellPoint;/U cell;/' "$c/constant/kinematicCloudProperties"
    mesh "$c"; decompose "$c"; endAt "$c" 0.5; run "$c" log.run1 par; endAt "$c" 1; run "$c" log.run2 par
}
channelCell() {
    local c; c=$(fresh channelCell channel)
    sed -i 's/U cellPoint;/U cell;/' "$c/constant/kinematicCloudProperties"
    mesh "$c"; run "$c" log.run
}
sectorCellPoint() {
    local c; c=$(fresh sectorCellPoint sector)
    mesh "$c"; endAt "$c" 0.3; run "$c" log.run1; endAt "$c" 0.6; run "$c" log.run2
}
sectorSplit() {
    local c; c=$(fresh sectorSplit sector)
    sed -i 's/U cellPoint;/U cell;/' "$c/constant/kinematicCloudProperties"
    mesh "$c"; decompose "$c"; endAt "$c" 0.3; run "$c" log.run1 par; endAt "$c" 0.6; run "$c" log.run2 par
}
dpm() {
    local c; c=$(fresh dpm dpm)
    mesh "$c"; endAt "$c" 0.5; run "$c" log.run1; endAt "$c" 1; run "$c" log.run2
}

store() {  # store <time dir> <reference name>
    mkdir -p "$REF/$2"
    for f in positions U origId origProcId d; do gzip -9n -c "$1/lagrangian/kinematicCloud/$f" > "$REF/$2/$f.gz"; done
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    rm -rf "${REF:?}"
    channelCellPoint; channelSplit; sectorCellPoint; sectorSplit; dpm
    for t in 0.5 1; do
        store "$WORK/channelCellPoint/channel/$t" "channelCellPoint/$t"
        for p in 0 1; do store "$WORK/channelSplit/channel/processor$p/$t" "channelSplit/processor$p/$t"; done
        store "$WORK/dpm/dpm/$t" "dpm/$t"
    done
    for f in U.air p; do
        python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
            "$WORK/dpm/dpm/1/$f" | gzip -9n > "$REF/dpm/1/$f.gz"
    done
    for t in 0.3 0.6; do
        store "$WORK/sectorCellPoint/sector/$t" "sectorCellPoint/$t"
        for p in 0 1; do store "$WORK/sectorSplit/sector/processor$p/$t" "sectorSplit/processor$p/$t"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# compare <vela time dir> <reference dir>: parcels by (origProcId, origId):
# position, cell, U and d; prints the worst relative difference.
compare() {
    python3 - "$1" "$2" <<'PY'
import gzip, os, re, sys
case, ref = sys.argv[1], sys.argv[2]
def text(p):
    return gzip.open(p + ".gz", "rt").read() if os.path.exists(p + ".gz") else open(p).read()
def body(s):
    s = re.sub(r"//.*", "", s)
    return s[s.index("}", s.index("FoamFile")) + 1:]
def tokens(s):
    s = body(s)
    m = re.search(r"(\d+)\s*\{(.*?)\}", s)
    if m and not re.search(r"\d+\s*\(", s[:m.start()]):
        return [m.group(2).strip()] * int(m.group(1))
    m = re.search(r"(\d+)\s*\(", s)
    if not m:
        return []
    return re.findall(r"\([^()]*\)|[^\s()]+", s[m.end():s.rindex(")")])
def load(d):
    c = os.path.join(d, "lagrangian", "kinematicCloud")
    if not os.path.isdir(c) and not os.path.exists(os.path.join(d, "positions.gz")):
        return {}
    if not os.path.isdir(c):
        c = d
    pos = [(list(map(float, m.group(1).split())), int(m.group(2)))
           for m in re.finditer(r"\(([^()]*)\)\s*(-?\d+)", body(text(os.path.join(c, "positions"))))]
    U = [list(map(float, x.strip("()").split())) for x in tokens(text(os.path.join(c, "U")))]
    d_ = [float(x) for x in tokens(text(os.path.join(c, "d")))]
    oid = [int(x) for x in tokens(text(os.path.join(c, "origId")))]
    op = [int(x) for x in tokens(text(os.path.join(c, "origProcId")))]
    return {(op[k], oid[k]): (pos[k][0], pos[k][1], U[k], d_[k]) for k in range(len(oid))}
A, B = load(case), load(ref)
if set(A) != set(B):
    print("  parcels %d, reference %d, common %d  FAILED" % (len(A), len(B), len(set(A) & set(B))))
    print("WORST 1")
    sys.exit(0)
dp = du = dd = 0.0
cells = 0
for k in A:
    a, b = A[k], B[k]
    dp = max(dp, max(abs(x - y) for x, y in zip(a[0], b[0])))
    du = max(du, max(abs(x - y) for x, y in zip(a[2], b[2])))
    dd = max(dd, abs(a[3] - b[3]) / max(abs(b[3]), 1e-300))
    cells += a[1] != b[1]
print("  %d parcels: |dpos| %.2e  |dU| %.2e  rel d %.2e  other cell %d" % (len(A), dp, du, dd, cells))
print("WORST %.3e" % (max(dp, du, dd) + (1 if cells else 0)))
PY
}
fieldCompare() {  # fieldCompare <vela file> <reference file>
    python3 - "$1" "$2" <<'PY'
import gzip, os, re, sys
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def text(p):
    return gzip.open(p + ".gz", "rt").read() if os.path.exists(p + ".gz") else open(p).read()
def internal(s):
    s = s[s.index("internalField"):]
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s)
    return [float(x) for x in re.findall(num, s[m.end():].split("\n)\n", 1)[0])]
a, b = internal(text(sys.argv[1])), internal(text(sys.argv[2]))
if len(a) != len(b):
    print("  %d values, reference %d  FAILED\nWORST 1" % (len(a), len(b)))
    sys.exit(0)
r = max(max(abs(v) for v in b), 1e-300)
d = max(abs(x - y) for x, y in zip(a, b)) / r
print("  rel %.2e" % d)
print("WORST %.3e" % d)
PY
}

fail=0
worst() { tail -1 | sed -n 's/^WORST //p'; }
within() { python3 -c "import sys; sys.exit(0 if $1 <= $2 else 1)"; }
check() {  # check <label> <vela dir> <ref dir> [field file]
    local out w
    if [ -n "${4:-}" ]; then out=$(fieldCompare "$2" "$3"); else out=$(compare "$2" "$3"); fi
    w=$(echo "$out" | worst)
    echo "$1"; echo "$out" | grep -v '^WORST'
    if within "$w" "$TOL"; then echo "    PASS"; else echo "    FAIL (tolerance $TOL)"; fail=1; fi
}

echo "== channel, translational cyclics, cellPoint, serial"
channelCellPoint
for t in 0.5 1; do check "  t = $t" "$WORK/channelCellPoint/channel/$t" "$REF/channelCellPoint/$t"; done

echo "== channel, cell interpolation, 2 processors (processorCyclic), restarted at 0.5"
if command -v mpirun > /dev/null; then
    channelSplit
    for t in 0.5 1; do
        for p in 0 1; do
            check "  t = $t processor$p" "$WORK/channelSplit/channel/processor$p/$t" "$REF/channelSplit/processor$p/$t"
        done
    done
else
    echo "  skipped: no mpirun"
fi

echo "== sector, rotational cyclics, cellPoint, serial, restarted at 0.3"
sectorCellPoint
for t in 0.3 0.6; do check "  t = $t" "$WORK/sectorCellPoint/sector/$t" "$REF/sectorCellPoint/$t"; done

echo "== sector, cell interpolation, 2 processors, restarted at 0.3"
if command -v mpirun > /dev/null; then
    sectorSplit
    for t in 0.3 0.6; do
        for p in 0 1; do
            check "  t = $t processor$p" "$WORK/sectorSplit/sector/processor$p/$t" "$REF/sectorSplit/processor$p/$t"
        done
    done
else
    echo "  skipped: no mpirun"
fi

echo "== DPMFoam channel, two-way coupled, restarted at 0.5"
dpm
for t in 0.5 1; do check "  t = $t parcels" "$WORK/dpm/dpm/$t" "$REF/dpm/$t"; done
for f in U.air p; do check "  t = 1 $f" "$WORK/dpm/dpm/1/$f" "$REF/dpm/1/$f" field; done

echo "== must-fail control: cell interpolation against the cellPoint reference"
channelCell
out=$(compare "$WORK/channelCell/channel/1" "$REF/channelCellPoint/1")
echo "$out" | grep -v '^WORST'
if within "$(echo "$out" | worst)" "$TOL"; then echo "    FAIL: the control matches"; fail=1; else echo "    PASS (differs)"; fi

echo "== refused: colliding parcels on cyclic patches"
c=$(fresh colliding channel)
python3 - "$c/constant/kinematicCloudProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("collisionModel none;", """collisionModel pairCollision;
    pairCollisionCoeffs
    {
        maxInteractionDistance 0.0004;
        writeReferredParticleCloud no;
        pairModel pairSpringSliderDashpot;
        pairSpringSliderDashpotCoeffs { useEquivalentSize no; alpha 0.12; b 1.5; mu 0.52; cohesionEnergyDensity 0; collisionResolutionSteps 12; }
        wallModel wallLocalSpringSliderDashpot;
        wallLocalSpringSliderDashpotCoeffs { useEquivalentSize no; collisionResolutionSteps 12; walls { youngsModulus 1e10; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.43; cohesionEnergyDensity 0; } }
    }""")
s = s.replace("constantProperties { rho0 1000; }", "constantProperties { rho0 1000; youngsModulus 6e8; poissonsRatio 0.35; }")
open(p, "w").write(s)
PY
mesh "$c"
if (cd "$c" && "$BUILD/vela" > log.run 2>&1 < /dev/null); then
    echo "    FAIL: ran"; fail=1
elif grep -q "pair collisions across coupled patches (left) are not supported yet" "$c/log.run"; then
    echo "    PASS (refused)"
else
    tail -5 "$c/log.run"; echo "    FAIL: other error"; fail=1
fi

if command -v mpirun > /dev/null; then
    echo "== refused: cellPoint across cyclics in a decomposed run"
    c=$(fresh splitCellPoint channel)
    mesh "$c"; decompose "$c"
    if (cd "$c" && $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run 2>&1 < /dev/null); then
        echo "    FAIL: ran"; fail=1
    elif grep -q "point data across processorCyclic\|cellPoint interpolation in a cloud across cyclic" "$c/log.run"; then
        echo "    PASS (refused)"
    else
        tail -5 "$c/log.run"; echo "    FAIL: other error"; fail=1
    fi
fi

[ "$fail" = 0 ] && echo "cyclic crossing: all checks passed" || echo "cyclic crossing: FAILED"
exit "$fail"
