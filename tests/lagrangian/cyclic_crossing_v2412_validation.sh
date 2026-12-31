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
# - mppic: MPPICFoam, the channel two-way coupled with 40 heavier parcels
#   (2e7 particles each), implicit packing (HarrisCrighton, limiting on),
#   relaxation damping (nonEquilibrium time scale: reads the dual averages
#   at the parcels), dual averaging; 0.1 s in steps of 0.01 s. The dual
#   averages are summed over the cyclic copies of a point
#   (globalMeshData::syncPointData); without that U.air is 3e-4 off.
#   * mppic: serial, stopped at 0.05 and restarted to 0.1.
#   * mppicSplitY: 2 processors split along y (cyclics kept whole on each
#     processor), restarted at 0.05 and run to 0.07 (the damping makes
#     round-off grow to 1e-8 by 0.1), against v2412's processor files.
#   * mppicSplitX (case mppicx): explicit packing instead (HarrisCrighton,
#     absolute limiting), no damping, parcels started next to the x
#     cyclics, 2 processors split along x (the x cyclic becomes
#     processorCyclic), 2 steps, against v2412's SERIAL run: v2412's own
#     run split across a periodic direction differs from its serial run
#     from the first step (also without particles), and splitting moves
#     any MPPIC run away from its serial one within a few steps (v2412's
#     own y split: 2e-5 with explicit packing, 3e-2 with relaxation
#     damping, which amplifies round-off in the velocity variance of
#     parcels injected with one velocity). After 2 steps the split run is
#     1e-11 from the serial one; without the sum across processorCyclic
#     it is 1e-4 off.
#   * mppicDefault: averagingMethod left out (v2106 and later: basic).
# - mppicsector: MPPICFoam in the 60-degree sector (rotational cyclics),
#   explicit packing and relaxation damping with dual averaging, 45 parcels
#   next to both cyclics in the swirl: the vector averages of a point's
#   cyclic copies are turned into each copy's frame (syncPointData with
#   mapDistribute::transform; without the turn the parcels are 3 m/s off).
#   * mppicSector: serial, stopped at 0.01 and restarted to 0.02.
#   * mppicSectorSplit: 2 processors along the axis (the cyclics stay whole
#     on each processor, their points shared), restarted at 0.01.
# - collide: icoUncoupledKinematicParcelFoam, the channel with 13 parcels
#   of 3 cm (pairCollision, pairSpringSliderDashpot,
#   wallLocalSpringSliderDashpot) from two injectors moving towards each
#   other: two pairs collide across the x cyclics and one across the z
#   cyclics (InteractionLists through globalIndexAndTransform: referred
#   cells and wall faces moved by each sign permutation of the
#   separations, also in a serial run); 0.1 s in steps of 1 ms.
#   * collide: serial, stopped at 0.05 and restarted to 0.1.
#   * collideSplitX, collideSplitY: 2 processors along x (the x cyclic
#     becomes processorCyclic) and along y, restarted at 0.05, against
#     v2412's processor files.
# Must-fail control: the channel with cell interpolation differs from the
# cellPoint reference (the comparison sees the interpolation).
# - channelCellPointSplitX, channelCellPointSplitY: the channel with
#   cellPoint interpolation on 2 processors across x (processorCyclic) and
#   along y (the cyclics stay whole on each processor, their points shared
#   by the processors), restarted at 0.5: volPointInterpolation's sums over
#   the processors, then the cyclic images (addSeparated), the
#   normalisation and pushUntransformedData; against v2412's processor
#   files.
# - sectorCellPointSplitA, sectorCellPointSplitB: the sector with cellPoint
#   on 2 processors, split so that the rotational cyclic stays whole on
#   one processor (2 1 1) and so that it becomes processorCyclic (1 2 1;
#   the transform from the refer patch's rotation axis and the face
#   furthest from it on each side, as processorCyclicPolyPatch does),
#   restarted at 0.3, against v2412's processor files.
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
channelCellPointSplit() {  # channelCellPointSplit <name> <n>
    local c; c=$(fresh "$1" channel)
    sed -i "s/n (2 1 1);/n ($2);/" "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"; endAt "$c" 0.5; run "$c" log.run1 par; endAt "$c" 1; run "$c" log.run2 par
}
sectorCellPointSplit() {  # sectorCellPointSplit <name> <n>
    local c; c=$(fresh "$1" sector)
    sed -i "s/n (2 1 1);/n ($2);/" "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"; endAt "$c" 0.3; run "$c" log.run1 par; endAt "$c" 0.6; run "$c" log.run2 par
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
mppic() {
    local c; c=$(fresh mppic mppic)
    mesh "$c"; endAt "$c" 0.05; run "$c" log.run1; endAt "$c" 0.1; run "$c" log.run2
}
mppicSplitY() {
    local c; c=$(fresh mppicSplitY mppic)
    sed -i 's/n (2 1 1);/n (1 2 1);/' "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"; endAt "$c" 0.05; run "$c" log.run1 par; endAt "$c" 0.07; run "$c" log.run2 par
}
mppicSplitX() {  # the reference is OpenFOAM's serial run
    local c; c=$(fresh mppicSplitX mppicx)
    mesh "$c"
    if [ -n "$VELA" ]; then
        decompose "$c"; run "$c" log.run par
        (cd "$c" && "$VELA" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -20 "$c/log.reconstructPar"; exit 1; }
    else
        run "$c" log.run
    fi
}
collide() {
    local c; c=$(fresh collide collide)
    mesh "$c"; endAt "$c" 0.05; run "$c" log.run1; endAt "$c" 0.1; run "$c" log.run2
}
collideSplit() {  # collideSplit <name> <n>
    local c; c=$(fresh "$1" collide)
    sed -i "s/n (2 1 1);/n ($2);/" "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"; endAt "$c" 0.05; run "$c" log.run1 par; endAt "$c" 0.1; run "$c" log.run2 par
}
mppicSector() {
    local c; c=$(fresh mppicSector mppicsector)
    mesh "$c"; endAt "$c" 0.01; run "$c" log.run1; endAt "$c" 0.02; run "$c" log.run2
}
mppicSectorSplit() {
    local c; c=$(fresh mppicSectorSplit mppicsector)
    sed -i 's/n (2 1 1);/n (1 1 2);/' "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"; endAt "$c" 0.01; run "$c" log.run1 par; endAt "$c" 0.02; run "$c" log.run2 par
}
reactSector() {  # reactingParcelFoam, evaporating parcels, cellPoint U
    local c; c=$(fresh reactSector reactsector)
    mesh "$c"; endAt "$c" 0.1; run "$c" log.run1; endAt "$c" 0.15; run "$c" log.run2
}
reactSectorSplit() {  # cell interpolation, the cyclic split into processorCyclic
    local c; c=$(fresh reactSectorSplit reactsector)
    sed -i '/interpolationSchemes/,/}/s/U               cellPoint;/U               cell;/' "$c/constant/reactingCloud1Properties"
    mesh "$c"; decompose "$c"; endAt "$c" 0.1; run "$c" log.run1 par; endAt "$c" 0.15; run "$c" log.run2 par
}
reactAmi() {  # reactingParcelFoam box, parcels through an internal cyclicAMI
    local c; c=$(fresh reactAmi reactami)
    mesh "$c"; run "$c" log.run
}
mppicDefault() {
    local c; c=$(fresh mppicDefault mppic)
    sed -i '/averagingMethod dual;/d' "$c/constant/kinematicCloudProperties"
    mesh "$c"; run "$c" log.run
}

store() {  # store <time dir> <reference name> [cloud]
    mkdir -p "$REF/$2"
    for f in positions U origId origProcId d; do gzip -9n -c "$1/lagrangian/${3:-kinematicCloud}/$f" > "$REF/$2/$f.gz"; done
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    rm -rf "${REF:?}"
    channelCellPoint; channelSplit; sectorCellPoint; sectorSplit; dpm
    channelCellPointSplit channelCellPointSplitX "2 1 1"; channelCellPointSplit channelCellPointSplitY "1 2 1"
    for t in 0.5 1; do
        store "$WORK/channelCellPoint/channel/$t" "channelCellPoint/$t"
        for p in 0 1; do
            store "$WORK/channelSplit/channel/processor$p/$t" "channelSplit/processor$p/$t"
            for n in channelCellPointSplitX channelCellPointSplitY; do
                store "$WORK/$n/channel/processor$p/$t" "$n/processor$p/$t"
            done
        done
        store "$WORK/dpm/dpm/$t" "dpm/$t"
    done
    for f in U.air p; do
        python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
            "$WORK/dpm/dpm/1/$f" | gzip -9n > "$REF/dpm/1/$f.gz"
    done
    sectorCellPointSplit sectorCellPointSplitA "2 1 1"; sectorCellPointSplit sectorCellPointSplitB "1 2 1"
    for t in 0.3 0.6; do
        store "$WORK/sectorCellPoint/sector/$t" "sectorCellPoint/$t"
        for p in 0 1; do
            store "$WORK/sectorSplit/sector/processor$p/$t" "sectorSplit/processor$p/$t"
            for n in sectorCellPointSplitA sectorCellPointSplitB; do
                store "$WORK/$n/sector/processor$p/$t" "$n/processor$p/$t"
            done
        done
    done
    mppic; mppicSplitY; mppicSplitX; mppicDefault
    collide; collideSplit collideSplitX "2 1 1"; collideSplit collideSplitY "1 2 1"
    for t in 0.05 0.1; do
        store "$WORK/collide/collide/$t" "collide/$t"
        for n in collideSplitX collideSplitY; do
            for p in 0 1; do store "$WORK/$n/collide/processor$p/$t" "$n/processor$p/$t"; done
        done
    done
    for t in 0.05 0.1; do store "$WORK/mppic/mppic/$t" "mppic/$t"; done
    for t in 0.05 0.07; do
        for p in 0 1; do store "$WORK/mppicSplitY/mppic/processor$p/$t" "mppicSplitY/processor$p/$t"; done
    done
    for n in mppic/mppic/0.1 mppicSplitX/mppicx/0.02 mppicDefault/mppic/0.1; do
        r="$REF/${n%%/*}/${n##*/}"
        mkdir -p "$r"
        for f in U.air p; do
            python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
                "$WORK/$n/$f" | gzip -9n > "$r/$f.gz"
        done
    done
    store "$WORK/mppicDefault/mppic/0.1" "mppicDefault/0.1"
    mppicSector; mppicSectorSplit
    for t in 0.01 0.02; do
        store "$WORK/mppicSector/mppicsector/$t" "mppicSector/$t"
        for p in 0 1; do store "$WORK/mppicSectorSplit/mppicsector/processor$p/$t" "mppicSectorSplit/processor$p/$t"; done
    done
    for f in U.air p; do
        python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
            "$WORK/mppicSector/mppicsector/0.02/$f" | gzip -9n > "$REF/mppicSector/0.02/$f.gz"
    done
    reactSector; reactSectorSplit
    for t in 0.1 0.15; do
        store "$WORK/reactSector/reactsector/$t" "reactSector/$t" reactingCloud1
        for p in 0 1; do
            store "$WORK/reactSectorSplit/reactsector/processor$p/$t" "reactSectorSplit/processor$p/$t" reactingCloud1
        done
    done
    reactAmi
    for t in 0.1 0.2; do store "$WORK/reactAmi/reactami/$t" "reactAmi/$t" reactingCloud1; done
    mkdir -p "$REF/reactSectorField/0.15"
    for f in U T; do
        python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
            "$WORK/reactSector/reactsector/0.15/$f" | gzip -9n > "$REF/reactSectorField/0.15/$f.gz"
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
    if not os.path.isdir(c):
        c = os.path.join(d, "lagrangian", "reactingCloud1")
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

echo "== MPPICFoam channel, implicit packing, dual averaging, restarted at 0.05"
mppic
for t in 0.05 0.1; do check "  t = $t parcels" "$WORK/mppic/mppic/$t" "$REF/mppic/$t"; done
for f in U.air p; do check "  t = 0.1 $f" "$WORK/mppic/mppic/0.1/$f" "$REF/mppic/0.1/$f" field; done

echo "== decomposePar of the MPPIC result at 0.1 (the cloud folder holds kinematicCloud:theta, a volScalarField)"
c="$WORK/mppicDecompose"
rm -rf "${c:?}"; cp -r "$WORK/mppic/mppic" "$c"
if (cd "$c" && "$BUILD/vela" decomposePar -latestTime > log.decomposePar 2>&1 < /dev/null); then
    n=0
    for p in 0 1; do
        k=$(sed -n '/^[0-9][0-9]*$/{p;q}' "$c/processor$p/0.1/lagrangian/kinematicCloud/origId")
        n=$((n + k))
    done
    if ls "$c"/processor*/0.1/lagrangian/kinematicCloud/ | grep -q theta; then
        echo "    FAIL: theta copied into the processor cloud folders"; fail=1
    elif [ "$n" = 40 ]; then
        echo "    PASS (40 parcels, theta left out as OpenFOAM does)"
    else
        echo "    FAIL: $n parcels"; fail=1
    fi
else
    tail -5 "$c/log.decomposePar"; echo "    FAIL: decomposePar stopped"; fail=1
fi

if command -v mpirun > /dev/null; then
    echo "== MPPICFoam channel, 2 processors along y, restarted at 0.05"
    mppicSplitY
    for t in 0.05 0.07; do
        for p in 0 1; do
            check "  t = $t processor$p" "$WORK/mppicSplitY/mppic/processor$p/$t" "$REF/mppicSplitY/processor$p/$t"
        done
    done
    echo "== MPPICFoam channel, explicit packing, 2 processors along x (processorCyclic), against the serial run"
    mppicSplitX
    for f in U.air p; do check "  t = 0.02 $f" "$WORK/mppicSplitX/mppicx/0.02/$f" "$REF/mppicSplitX/0.02/$f" field; done
else
    echo "  MPPIC split runs skipped: no mpirun"
fi

echo "== MPPICFoam channel, averagingMethod left out (basic)"
mppicDefault
check "  t = 0.1 parcels" "$WORK/mppicDefault/mppic/0.1" "$REF/mppicDefault/0.1"
for f in U.air p; do check "  t = 0.1 $f" "$WORK/mppicDefault/mppic/0.1/$f" "$REF/mppicDefault/0.1/$f" field; done

echo "== MPPICFoam sector, rotational cyclics, explicit packing and damping, restarted at 0.01"
mppicSector
for t in 0.01 0.02; do check "  t = $t parcels" "$WORK/mppicSector/mppicsector/$t" "$REF/mppicSector/$t"; done
for f in U.air p; do check "  t = 0.02 $f" "$WORK/mppicSector/mppicsector/0.02/$f" "$REF/mppicSector/0.02/$f" field; done
if command -v mpirun > /dev/null; then
    echo "== MPPICFoam sector, 2 processors along the axis, restarted at 0.01"
    mppicSectorSplit
    for t in 0.01 0.02; do
        for p in 0 1; do
            check "  t = $t processor$p" "$WORK/mppicSectorSplit/mppicsector/processor$p/$t" "$REF/mppicSectorSplit/processor$p/$t"
        done
    done
fi

echo "== reactingParcelFoam sector, rotational cyclics, evaporating parcels, cellPoint, restarted at 0.1"
reactSector
for t in 0.1 0.15; do check "  t = $t parcels" "$WORK/reactSector/reactsector/$t" "$REF/reactSector/$t"; done
for f in U T; do check "  t = 0.15 $f" "$WORK/reactSector/reactsector/0.15/$f" "$REF/reactSectorField/0.15/$f" field; done
if command -v mpirun > /dev/null; then
    # Parcels cross the cyclic between the processors (processorCyclic):
    # their U must be turned there (0.12.1 left it as it was).
    echo "== reactingParcelFoam sector, cell interpolation, 2 processors across the cyclic, restarted at 0.1"
    reactSectorSplit
    for t in 0.1 0.15; do
        for p in 0 1; do
            check "  t = $t processor$p" "$WORK/reactSectorSplit/reactsector/processor$p/$t" "$REF/reactSectorSplit/processor$p/$t"
        done
    done
fi

echo "== reactingParcelFoam box, parcels crossing an internal cyclicAMI, serial"
reactAmi
for t in 0.1 0.2; do check "  t = $t parcels" "$WORK/reactAmi/reactami/$t" "$REF/reactAmi/$t"; done
if command -v mpirun > /dev/null; then
    # OpenFOAM (Cloud::checkPatches) refuses a cloud when an AMI's sides
    # are not on one processor; Vela used to drop the parcels reaching it.
    echo "== reactingParcelFoam box, the cyclicAMI split between 2 processors: refused"
    c=$(fresh reactAmiSplit reactami)
    sed -i 's/n (2 1 1);/n (1 1 2);/' "$c/system/decomposeParDict"
    mesh "$c"; decompose "$c"
    if (cd "$c" && $MPIRUN -np 2 "$VELA" -parallel > log.run 2>&1 < /dev/null); then
        echo "    FAIL: the run went on"; fail=1
    elif grep -q "unsupported \[decomposePar\]: particle tracking across cyclicAMI patches" "$c/log.run"; then
        echo "    PASS (refused)"
    else
        tail -5 "$c/log.run"; echo "    FAIL: not the refusal"; fail=1
    fi
fi

echo "== must-fail control: cell interpolation against the cellPoint reference"
channelCell
out=$(compare "$WORK/channelCell/channel/1" "$REF/channelCellPoint/1")
echo "$out" | grep -v '^WORST'
if within "$(echo "$out" | worst)" "$TOL"; then echo "    FAIL: the control matches"; fail=1; else echo "    PASS (differs)"; fi

echo "== colliding parcels across the x and z cyclics, serial, restarted at 0.05"
collide
for t in 0.05 0.1; do check "  t = $t" "$WORK/collide/collide/$t" "$REF/collide/$t"; done
if command -v mpirun > /dev/null; then
    for n in collideSplitX:"2 1 1" collideSplitY:"1 2 1"; do
        echo "== colliding parcels, 2 processors (${n#*:}), restarted at 0.05"
        collideSplit "${n%%:*}" "${n#*:}"
        for t in 0.05 0.1; do
            for p in 0 1; do
                check "  t = $t processor$p" "$WORK/${n%%:*}/collide/processor$p/$t" "$REF/${n%%:*}/processor$p/$t"
            done
        done
    done
fi

if command -v mpirun > /dev/null; then
    for n in channelCellPointSplitX:"2 1 1" channelCellPointSplitY:"1 2 1"; do
        echo "== channel, cellPoint, 2 processors (${n#*:}), restarted at 0.5"
        channelCellPointSplit "${n%%:*}" "${n#*:}"
        for t in 0.5 1; do
            for p in 0 1; do
                check "  t = $t processor$p" "$WORK/${n%%:*}/channel/processor$p/$t" "$REF/${n%%:*}/processor$p/$t"
            done
        done
    done
    for n in sectorCellPointSplitA:"2 1 1" sectorCellPointSplitB:"1 2 1"; do
        echo "== sector, rotational cyclics, cellPoint, 2 processors (${n#*:}), restarted at 0.3"
        sectorCellPointSplit "${n%%:*}" "${n#*:}"
        for t in 0.3 0.6; do
            for p in 0 1; do
                check "  t = $t processor$p" "$WORK/${n%%:*}/sector/processor$p/$t" "$REF/${n%%:*}/processor$p/$t"
            done
        done
    done
fi

[ "$fail" = 0 ] && echo "cyclic crossing: all checks passed" || echo "cyclic crossing: FAILED"
exit "$fail"
