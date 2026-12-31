#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a decomposed kOmegaSST run in which one processor holds
# no face of the omegaWallFunction patch: a user's own 2-D channel with a
# square cylinder (simpleFoam, turbulentIntensityKineticEnergyInlet,
# turbulentMixingLengthFrequencyInlet, symmetryPlane sides), split in two
# along x (hierarchical), the cylinder wholly on processor 0. VelaCFD's
# wall function returned early on processor 1 before an exchange that
# processor 0 made, so the run died with MPI_ERR_TRUNCATE in the first
# iteration.
# Compared with OpenFOAM v1912's decomposed run after 20 iterations
# (reconstructed, stored in tests/solvers/data/sstEmptyWallRank/reference):
# U, p, k, omega and nut to 1e-10 relative.
# Second check: the same mesh with both sides in one symmetryPlane patch
# (not planar) must stop in blockMesh, as every OpenFOAM version does.
# Needs mpirun.
#
# Usage: tests/solvers/sst_empty_wall_rank_validation.sh <build-dir> [work-dir]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: $0 <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/sstEmptyWallRank"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v mpirun > /dev/null || { echo "mpirun not found"; exit 1; }
MPIRUN="mpirun --oversubscribe -np 2"
[ "$(id -u)" = 0 ] && MPIRUN="mpirun --allow-run-as-root --oversubscribe -np 2"
FAILED=""

unpack() { rm -rf "${1:?}"; mkdir -p "$1"; tar -xzf "$REF/case.tar.gz" -C "$1"; }

echo "== decomposed kOmegaSST, processor 1 without wall faces, against OpenFOAM v1912"
C="$WORK/case"
unpack "$C"
if (cd "$C" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" decomposePar > log.dp 2>&1 &&
    OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact $MPIRUN "$BUILD/vela" -parallel > log.run 2>&1 &&
    "$BUILD/vela" reconstructPar -latestTime > log.rp 2>&1); then
    python3 - "$REF/reference" "$C/20" <<'PY' || FAILED="$FAILED fields"
import gzip, re, sys
ref, d = sys.argv[1], sys.argv[2]
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def internal(s):
    i = s.index("internalField")
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
    body = s[i + m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
ok = True
for f in ("U", "p", "k", "omega", "nut"):
    a = internal(gzip.open(f"{ref}/{f}.gz", "rt").read())
    b = internal(open(f"{d}/{f}").read())
    if len(a) != len(b):
        print(f"   {f}: {len(b)} values, OpenFOAM {len(a)}"); ok = False; continue
    e = max(abs(x - y) for x, y in zip(a, b)) / max(max(abs(x) for x in a), 1e-300)
    print(f"   {f}: rel {e:.2e}" + ("" if e <= 1e-10 else "  FAILED"))
    ok = ok and e <= 1e-10
sys.exit(0 if ok else 1)
PY
else
    echo "   the decomposed run failed:"; grep -m3 -E "MPI_ERR|FATAL|rror" "$C/log.run" || tail -n 3 "$C/log.run"
    FAILED="$FAILED run"
fi

echo "== a symmetryPlane patch that is not planar must stop blockMesh"
N="$WORK/nonplanar"
unpack "$N"
python3 - "$N/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
b = re.search(r" bottom \{ type symmetryPlane; faces \((.*?)\); \}\n", s)
t = re.search(r" top \{ type symmetryPlane; faces \((.*?)\); \}\n", s)
s = s.replace(t.group(0), "").replace(b.group(0), " sides { type symmetryPlane; faces (%s %s); }\n" % (b.group(1), t.group(1)))
open(p, "w").write(s)
PY
if (cd "$N" && "$BUILD/vela" blockMesh > log.bm 2>&1); then
    echo "   blockMesh ran"; FAILED="$FAILED nonplanar"
elif grep -q "Symmetry plane 'sides' is not planar" "$N/log.bm" && [ ! -f "$N/constant/polyMesh/points" ]; then
    echo "   stopped: Symmetry plane 'sides' is not planar"
else
    echo "   stopped for another reason:"; tail -n 3 "$N/log.bm"; FAILED="$FAILED nonplanar"
fi

if [ -n "$FAILED" ]; then echo "FAILED:$FAILED"; exit 1; fi
echo "PASS"
