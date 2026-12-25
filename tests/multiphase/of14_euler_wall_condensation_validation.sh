#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's multiphaseEuler wallCondensation fvModel
# with FickianEddyDiffusivity (Fuller binary diffusion) in the gas phase: the
# condensation rate of H2O on the walls whose alphat is
# alphatPhaseChangeWallFunction, the alphat it gives both phases, the latent
# heat (all of it to the vapour) and the mass and specie sources, next to a
# massDiffusionLimitedPhaseChange model.
#
# The case is OpenFOAM 14's multiphaseEuler/wallCondensation tutorial
# (stored in tests/multiphase/data/of14WallCondensation/case.tgz with its
# mesh), 2 steps of 1e-4 s, every linear solver converged (tolerance 1e-15,
# relTol 0) and upwind convection, without its function objects. The fields
# at 2e-4 s are compared with what OpenFOAM 14 computed for the same case,
# stored gzipped next to it. Checks: the fields and wallCondensation:mDot
# (with its patch entries condensing, alphatLiquid and alphatVapour) match;
# the same case without the wallCondensation model must FAIL.
#
# Usage: tests/multiphase/of14_euler_wall_condensation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_euler_wall_condensation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_euler_wall_condensation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14WallCondensation"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-7
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
CMP="T.gas T.liquid U.gas U.liquid alpha.gas H2O.gas p alphat.gas alphat.liquid nut.gas k.gas wallCondensation:mDot"
END=0.0002

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

makeCase() {  # <dir>
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tgz" -C "$1"
}

fail=0
c="$WORK/wallCondensation"
makeCase "$c"
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
grep -q "^wallCondensation: wallCondensation" "$c/log.vela" || { echo "  log does not name wallCondensation  FAILED"; fail=1; }
echo "== wallCondensation: fields at $END against OpenFOAM 14"
python3 "$FIELDS" "$c/$END" "$ref" $TOL $CMP || fail=1
# The wall patch's entries of the rate field.
for k in condensing alphatLiquid alphatVapour; do
    python3 - "$c/$END/wallCondensation:mDot" "$ref/wallCondensation:mDot" "$k" <<'PY' || fail=1
import re, sys
def entry(p, key):
    s = open(p).read()
    b = s[s.index("wall_cooled"):]
    b = b[:b.index("}")]
    m = re.search(key + r"\s+(uniform\s+(\S+);|nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\))", b)
    if not m:
        sys.exit("no " + key + " in " + p)
    if m.group(2) is not None:
        return [float(m.group(2))]
    return [float(x) for x in m.group(4).split()]
a, b, key = entry(sys.argv[1], sys.argv[3]), entry(sys.argv[2], sys.argv[3]), sys.argv[3]
if len(a) != len(b):
    sys.exit("  wall_cooled %s: %d values, OpenFOAM %d  FAILED" % (key, len(a), len(b)))
scale = max(max(abs(x) for x in b), 1e-300)
d = max(abs(x - y) for x, y in zip(a, b)) / scale
ok = d <= 1e-7
print("  wall_cooled %-12s rel %.3g %s" % (key, d, "ok" if ok else "FAILED"))
sys.exit(0 if ok else 1)
PY
done

# Must-fail control: the same case without the wallCondensation model.
cc="$WORK/control"
makeCase "$cc"
python3 - "$cc/constant/fvModels" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s2 = re.sub(r"\nwallCondensation\s*\{(?:[^{}]|\{[^{}]*\})*\}", "\n", s, count=1)
if s2 == s:
    sys.exit("control: no wallCondensation entry in " + p)
open(p, "w").write(s2)
PY
for f in alphat.gas alphat.liquid; do
    sed -i 's/alphatPhaseChangeWallFunction;/compressible::alphatJayatillekeWallFunction;/' "$cc/0/$f"
done
(cd "$cc" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the control"; tail -20 "$cc/log.vela"; exit 1; }
if python3 "$FIELDS" "$cc/$END" "$ref" $TOL ${CMP% wallCondensation:mDot} > /dev/null; then
    echo "  control without wallCondensation: the fields match the reference  FAILED"; fail=1
else
    echo "PASS must-fail control (no wallCondensation model)"
fi

[ $fail -eq 0 ] && echo "OpenFOAM 14 wallCondensation: match OpenFOAM 14" || { echo "OpenFOAM 14 wallCondensation: FAILED"; exit 1; }
