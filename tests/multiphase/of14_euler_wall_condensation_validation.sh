#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's multiphaseEuler condensation fvModels with
# FickianEddyDiffusivity (Fuller binary diffusion) in the gas phase:
# wallCondensation (the condensation rate of H2O on the walls whose alphat is
# alphatPhaseChangeWallFunction, the alphat it gives both phases, the latent
# heat, all of it to the vapour, and the mass and specie sources) and
# phaseSurfaceCondensation (condensation on a stationary solid phase at the
# surface temperature, with its diffusive mass transfer and the heat it moves
# from the solid to the vapour), next to massDiffusionLimitedPhaseChange, and
# OpenFOAM 14's meanInletOutlet species outlets.
#
# The cases are OpenFOAM 14's multiphaseEuler/wallCondensation and
# multiphaseEuler/condenser tutorials (stored in
# tests/multiphase/data/of14WallCondensation/<case>/case.tgz with their
# meshes), 2 steps of 1e-4 s, every linear solver converged (tolerance 1e-15,
# relTol 0) and upwind convection, without their function objects. The fields
# at 2e-4 s are compared with what OpenFOAM 14 computed for the same cases,
# stored gzipped next to them. Checks: the fields and the models' mDot (and
# the condensing walls' condensing, alphatLiquid and alphatVapour) match; each
# case without its condensation model must FAIL.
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
declare -A CMP=(
    [wallCondensation]="T.gas T.liquid U.gas U.liquid alpha.gas H2O.gas p alphat.gas alphat.liquid nut.gas k.gas wallCondensation:mDot"
    [condenser]="T.gas T.solid U.gas alpha.gas H2O.gas p alphat.gas wallCondensation:mDot solidCondensation:mDot")
declare -A MODEL=([wallCondensation]=wallCondensation [condenser]=solidCondensation)
END=0.0002

makeCase() {  # <case> <dir>
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$REF/$1/case.tgz" -C "$2"
}

# wallEntries <vela file> <reference file>: the condensing walls' entries.
wallEntries() {
    python3 - "$1" "$2" <<'PY'
import re, sys
def walls(p):
    s = open(p).read()
    out = {}
    for m in re.finditer(r"\n    (\w+)\n    \{([^}]*)\}", s):
        b = m.group(2)
        if "wallCondensationPhaseChangeRate" not in b:
            continue
        e = {}
        for key in ("condensing", "alphatLiquid", "alphatVapour"):
            k = re.search(key + r"\s+(uniform\s+(\S+);|nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\))", b)
            if not k:
                sys.exit("no " + key + " on " + m.group(1) + " in " + p)
            e[key] = [float(k.group(2))] if k.group(2) is not None else [float(x) for x in k.group(4).split()]
        out[m.group(1)] = e
    return out
a, b = walls(sys.argv[1]), walls(sys.argv[2])
if not b or sorted(a) != sorted(b):
    sys.exit("  condensing walls %s, OpenFOAM %s  FAILED" % (sorted(a), sorted(b)))
ok = True
for w in sorted(b):
    for key in ("condensing", "alphatLiquid", "alphatVapour"):
        x, y = a[w][key], b[w][key]
        if len(x) == 1 and len(y) > 1:
            x = x * len(y)
        if len(y) == 1 and len(x) > 1:
            y = y * len(x)
        if len(x) != len(y):
            print("  %s %s: %d values, OpenFOAM %d  FAILED" % (w, key, len(x), len(y)))
            ok = False
            continue
        d = max(abs(u - v) for u, v in zip(x, y)) / max(max(abs(v) for v in y), 1e-300)
        good = d <= 1e-7
        ok = ok and good
        print("  %s %-12s rel %.3g %s" % (w, key, d, "ok" if good else "FAILED"))
sys.exit(0 if ok else 1)
PY
}

# dropModel <fvModels file> <model name>
dropModel() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, name = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = re.sub(r"\n" + name + r"\s*\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}", "\n", s, count=1)
if s2 == s:
    sys.exit("control: no " + name + " entry in " + p)
open(p, "w").write(s2)
PY
}

fail=0
for n in wallCondensation condenser; do
    ref="$WORK/$n.ref"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in ${CMP[$n]}; do gunzip -c "$REF/$n/$f.gz" > "$ref/$f"; done
    c="$WORK/$n"
    makeCase "$n" "$c"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
    grep -q "^wallCondensation: wallCondensation" "$c/log.vela" || { echo "  log does not name wallCondensation  FAILED"; fail=1; }
    echo "== $n: fields at $END against OpenFOAM 14"
    python3 "$FIELDS" "$c/$END" "$ref" $TOL ${CMP[$n]} || fail=1
    wallEntries "$c/$END/wallCondensation:mDot" "$ref/wallCondensation:mDot" || fail=1
    # Must-fail control: the same case without its condensation model (the
    # wall model's walls back to plain Jayatilleke alphat).
    cc="$WORK/$n.control"
    makeCase "$n" "$cc"
    dropModel "$cc/constant/fvModels" "${MODEL[$n]}"
    if [ "${MODEL[$n]}" = wallCondensation ]; then
        for f in alphat.gas alphat.liquid; do
            sed -i 's/alphatPhaseChangeWallFunction;/compressible::alphatJayatillekeWallFunction;/' "$cc/0/$f"
        done
    fi
    (cd "$cc" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $n control"; tail -20 "$cc/log.vela"; exit 1; }
    if python3 "$FIELDS" "$cc/$END" "$ref" $TOL T.gas H2O.gas U.gas p > /dev/null; then
        echo "  $n control without ${MODEL[$n]}: the fields match the reference  FAILED"
        fail=1
    else
        echo "PASS must-fail control ($n without ${MODEL[$n]})"
    fi
done

[ $fail -eq 0 ] && echo "OpenFOAM 14 condensation models: match OpenFOAM 14" || { echo "OpenFOAM 14 condensation models: FAILED"; exit 1; }
