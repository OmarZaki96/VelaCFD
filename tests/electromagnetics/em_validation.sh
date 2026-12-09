#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the electromagnetics solvers: VelaCFD (the `vela`
# command) against a real OpenFOAM installation, on the v1912 tutorials:
#   - chargedWire (electrostaticFoam), the tutorial's 400 steps with every
#     equation solved to 1e-14, compared at 1e-9 at two times;
#   - chargedWireTutorial: the tutorial as given (relTol 0.2, the
#     symGaussSeidel smoother for rho), whose transient depends on the linear
#     solvers; compared at its steady state (t = 0.02) at 1e-4;
#   - hartmann (mhdFoam): 20 steps with every equation solved to 1e-14,
#     compared at 1e-9 at two times;
#   - hartmannTutorial: the tutorial's solvers and 400 steps, compared at
#     t = 1 and 2 at 1e-4 (U, p, B);
#   - magnets (magneticFoam, no v1912 tutorial): the case in
#     tests/electromagnetics/magnets, compared at 1e-9.
# VelaCFD runs with -strict, so every setting of these cases must be
# honoured.
#
# Must-fail controls: each comparison is repeated with a physical property
# changed by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs chargedWire twice with binary output and requires
# identical bytes; its control changes the property by one unit in the last
# place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/electromagnetics/em_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: em_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v electrostaticFoam >/dev/null || { echo "OpenFOAM is not sourced (electrostaticFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/electromagnetics/electrostaticFoam/chargedWire" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/electromagnetics"
echo "== OpenFOAM: $(command -v electrostaticFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # dst tutorial
    rm -rf "$1"
    cp -r "$TUT/$2" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/0.[0-9]* "$1"/log.* "$1"/constant/polyMesh
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    local C="$1/system/controlDict"
    for e in "writeFormat ascii" "writePrecision 17" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$C"
    done
}
tight() {  # case field... (symmetric:field for a symmetric matrix)
    local c=$1 f
    shift
    for f in "$@"; do
        if [[ $f == symmetric:* ]]; then
            fd -entry "solvers/${f#symmetric:}" -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' \
                "$c/system/fvSolution"
        else
            fd -entry "solvers/$f" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }' \
                "$c/system/fvSolution"
        fi
    done
}
perturb() {  # file keyword factor|ulp: the value of "keyword name [dims] value;" or "keyword value;"
    python3 - "$1" "$2" "$3" <<'PY'
import math, re, sys
p, key, how = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
m = re.compile(r"^(\s*" + re.escape(key) + r"\b[^;]*?)([-+0-9.eE]+)\s*;", re.M).search(s)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: {key} {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
# name tolerance control-file control-keyword times fields
cases=()

c="$WORK/chargedWire"
newCase "$c" electrostaticFoam/chargedWire
tight "$c" symmetric:phi rho
cases+=("chargedWire 1e-9 constant/physicalProperties k 0.005,0.02 phi,rho")

c="$WORK/chargedWireTutorial"
newCase "$c" electrostaticFoam/chargedWire
# At steady state the charge mobility k only sets the time scale, so this
# case's control changes epsilon0.
cases+=("chargedWireTutorial 1e-4 constant/physicalProperties epsilon0 0.02 phi,rho")

# mhdFoam: the controlDict's components(U) function object is removed (it is
# not part of the solver, and Debian's v1912 aborts in its sha1 digest).
c="$WORK/hartmann"
newCase "$c" mhdFoam/hartmann
rm -f "$c"/0/Ux "$c"/0/Uy "$c"/0/Uz
fd -entry functions -remove "$c/system/controlDict"
cp -r "$c" "$WORK/hartmannTutorial"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
tight "$c" symmetric:p symmetric:pFinal symmetric:pB symmetric:pBFinal U B
cases+=("hartmann 1e-9 constant/transportProperties sigma 0.05,0.1 U,p,B,pB,phi,phiB")
# The tutorial as given (p and pB to 1e-6 and 1e-5 absolute, U and B with
# symGaussSeidel) for its 400 steps. pB is a Lagrange multiplier that only
# keeps div(B) = 0 and carries the linear-solver tolerance (about 5e-4
# relative), so it is compared in the tight case only.
cases+=("hartmannTutorial 1e-4 constant/transportProperties sigma 1,2 U,p,B")

# magneticFoam has no v1912 tutorial: tests/electromagnetics/magnets holds two
# permanent magnets (faceZones from topoSet) on a skewed mesh with two
# non-orthogonal correctors. v1912's H and B carry the Debian build's
# tensor & vector aliasing defect (fvc::reconstruct: in odd cells y uses the
# new x), which VELA_EMULATE_V1912_ALIASING=1 reproduces; psi is unaffected.
c="$WORK/magnets"
rm -rf "$c" && cp -r "$HERE/magnets" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && rm -rf constant/polyMesh/sets) ||
    { echo "magnets: mesh generation failed"; exit 1; }
cases+=("magnets 1e-9 constant/transportProperties Mr1 1 psi,H,B")
declare -A velaEnv=([magnets]="VELA_EMULATE_V1912_ALIASING=1")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file [VAR=value...]
    env "${@:3}" "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
app() { foamDictionary -entry application -value "$1/system/controlDict"; }
compareTimes() {  # vela-dir openfoam-dir tolerance times fields
    local v=$1 o=$2 tol=$3 rc=0 t
    for t in ${4//,/ }; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$v/$t" "$o/$t" "$tol" ${5//,/ } || rc=1
    done
    return $rc
}
for entry in "${cases[@]}"; do
    read -r name tol cfile ckey times fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    a=$(app "$c")
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && "$a" > "log.$a" 2>&1) || { echo "$name: $a failed"; tail "$c/log.$a"; exit 1; }
    # shellcheck disable=SC2086
    vela "$v" "$v/log.vela" ${velaEnv[$name]:-} || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name ($a, t = $times)"
    compareTimes "$v" "$c" "$tol" "$times" "$fields" || fail=1
    perturb "${v}_control/$cfile" "$ckey" 1.001
    # shellcheck disable=SC2086
    vela "${v}_control" "${v}_control/log.vela" ${velaEnv[$name]:-} || { echo "$name: control run failed"; fail=1; continue; }
    if compareTimes "${v}_control" "$c" "$tol" "$times" "$fields" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in k gives different bytes.
d="$WORK/chargedWire_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/chargedWire" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.electrostaticFoam
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
    fd -entry endTime -set 0.005 "$d$k/system/controlDict"
done
perturb "${d}ulp/constant/physicalProperties" k ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (chargedWire, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.005" "${d}2/0.005" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.005" "${d}ulp/0.005" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all electromagnetics validation gates passed"
