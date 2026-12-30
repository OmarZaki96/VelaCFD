#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the transonic pressure-based solvers on an aerofoil:
# RAE 2822 case 9 (AGARD AR-138; Mach 0.734, incidence 2.79 deg, Reynolds
# number 6.5e6, k-omega SST, freestream far field) on VelaCFD's own C-grid
# (rae2822_mesh.py level 0: 10,752 cells, first cell 6e-6 chord), VelaCFD
# (the `vela` command) against a real OpenFOAM installation. See
# docs/transonic-validation.md for the full study.
#
# Linear solvers converged to 1e-14 (rae2822_case.py --tight), from the
# uniform start:
# 1) rhoSimpleFoam, `transonic yes`, `consistent yes`, relaxation 0.3, upwind
#    transonic pressure convection, five iterations: U, p, T, rho, k, omega
#    to 1e-8, nut to 1e-6, and the forceCoeffs output (lift, drag, moment)
#    to 1e-8.
# 2) rhoPimpleFoam with local time stepping (localEuler, maxCo 0.5),
#    `transonic yes`, limitedLinear 1 transonic pressure convection, three
#    steps: the same. (The gap grows about tenfold a step from round-off: the
#    limiters of the shock region amplify it.)
# nut is held to 1e-6 because it amplifies round-off: in the wake cells
# right behind the trailing edge, grad(U) of a nearly uniform 235 m/s field
# across 1e-5-chord cells loses about four digits (wall distance and k,
# omega agree to 1e-11 there).
#
# Must-fail control: the VelaCFD copy of 1) with `transonic no`.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/transonic_rae2822_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: transonic_rae2822_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS_CMP="$HERE/compare_fields.py"
export VELA_SOLVER_SELECTION=exact
echo "== OpenFOAM: $(command -v rhoSimpleFoam), work dir: $WORK"

# The Ubuntu/Debian v1912 package aborts whenever controlDict has
# `functions` (dictionary::digest); a preloaded stub returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

mesh="$WORK/mesh"
rm -rf "${mesh:?}"
python3 "$HERE/rae2822_mesh.py" "$mesh" 0

# setup <dir> <simple|lts> <case options...>
setup() {
    local d=$1
    shift
    rm -rf "${d:?}"
    mkdir -p "$d"
    cp -r "$mesh/constant" "$d/"
    python3 "$HERE/rae2822_case.py" "$d" "$@"
}

# compare_forces <OpenFOAM case> <VelaCFD case>: forceCoeffs rows to 1e-8 of
# each column's largest magnitude.
compare_forces() {
    python3 - "$1/postProcessing/forces/0/coefficient.dat" "$2/postProcessing/forces/0/coefficient.dat" <<'PY'
import sys
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith('#')]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("forceCoeffs: %d rows (OpenFOAM) vs %d (VelaCFD)" % (len(a), len(b)))
worst = 0.0
for k in range(1, len(a[0])):
    ref = max(abs(r[k]) for r in a) or 1.0
    worst = max(worst, max(abs(r[k] - s[k]) for r, s in zip(a, b)) / ref)
print("  forceCoeffs: %d rows, max relative difference %.2e" % (len(a), worst))
sys.exit(0 if worst < 1e-8 else 1)
PY
}

fail=0
run_pair() {
    local name=$1 app=$2 n=$3 mode=$4
    shift 4
    local o="$WORK/$name-openfoam" v="$WORK/$name-vela"
    setup "$o" "$mode" "$n" "$@"
    setup "$v" "$mode" "$n" "$@"
    (cd "$o" && LD_PRELOAD="$PRELOAD" "$app" > log.openfoam 2>&1) || { echo "$name: OpenFOAM failed"; tail -20 "$o/log.openfoam"; exit 1; }
    (cd "$v" && "$BUILD/vela" > log.vela 2>&1) || { echo "$name: VelaCFD failed"; tail -20 "$v/log.vela"; exit 1; }
    echo "== $name"
    python3 "$FIELDS_CMP" "$o/$n" "$v/$n" 1e-8 U p T rho k omega || fail=1
    python3 "$FIELDS_CMP" "$o/$n" "$v/$n" 1e-6 nut || fail=1
    compare_forces "$o" "$v" || fail=1
}

run_pair simple rhoSimpleFoam 5 simple --upwind-p --relax 0.3 --tight
run_pair lts rhoPimpleFoam 3 lts --maxco 0.5 --tight

# --- must-fail control --------------------------------------------------------
c="$WORK/control-vela"
setup "$c" simple 5 --upwind-p --relax 0.3 --tight
sed -i 's/transonic yes;/transonic no;/' "$c/system/fvSolution"
(cd "$c" && "$BUILD/vela" > log.vela 2>&1) || true
if [ -d "$c/5" ] && python3 "$FIELDS_CMP" "$WORK/simple-openfoam/5" "$c/5" 1e-8 U p > /dev/null; then
    echo "FAIL: the must-fail control (transonic no) matched"
    fail=1
else
    echo "== must-fail control (transonic no) differs, as it should"
fi

[ $fail = 0 ] && echo "PASS: transonic RAE 2822 (rhoSimpleFoam, rhoPimpleFoam local time stepping) matches OpenFOAM" || { echo "FAIL"; exit 1; }
