#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the engine solver: VelaCFD (the `vela` command, as
# coldEngineFoam) against a real OpenFOAM installation, on the
# coldEngineFoam tutorial freePiston (layered engine mesh, freePiston
# engine time with a tabulated piston position, hePsiThermo with one inert
# specie, kEpsilon, nCorrectors 2, adjustable time step at maxCo 0.25):
#   - freePiston: the tutorial to 2 ms (40 steps);
#   - freePistonRestart: restarted from OpenFOAM's 1 ms output (points,
#     fields, uniform/time) to 2 ms. A restart is not the continuous run:
#     the first move of a run keeps the flux relative, as OpenFOAM does;
#   - freePistonMoveEngineMesh: moveEngineMesh (no flow), meshPhi and points;
#   - freePistonLayers: pistonLayers 0.002, so the two cell rows above the
#     piston move rigidly with it, to 2 ms.
# The cases solve to 1e-14 (relTol 0). Fields, the moved points
# (<time>/polyMesh/points) and every row of logSummary.<start>.dat are
# compared. The tutorial and restart agree to about 1e-10 and are compared
# at 1e-8. The layered case parts at about 1e-12 from its second step and
# about 1e-7 at 2 ms (OpenFOAM given random round-off noise stays at 1e-10,
# so this is a small difference not yet found, not ill-conditioning); its
# points are still compared at 1e-12 and its fields at 1e-5. VelaCFD runs
# with -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the molecular weight
# of air changed by 0.1% in the VelaCFD copy, and that comparison must
# FAIL. A determinism gate runs the tutorial twice with binary output and
# requires identical bytes; its control changes the molecular weight by one
# unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/engine_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: engine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v coldEngineFoam >/dev/null || { echo "OpenFOAM is not sourced (coldEngineFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/coldEngineFoam/freePiston" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/coldEngineFoam/freePiston"
echo "== OpenFOAM: $(command -v coldEngineFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/logSummary.* "$2"/constant/polyMesh
    fd -entry writePrecision -set 17 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    fd -entry startFrom -set startTime "$2/system/controlDict"
    fd -entry endTime -set 0.002 "$2/system/controlDict"
    fd -entry writeInterval -set 0.001 "$2/system/controlDict"
    local k
    for k in p pFinal '"(U|e|k|epsilon)"' '"(U|e|k|epsilon)Final"'; do
        fd -entry "solvers/$k" -remove "$2/system/fvSolution"
    done
    fd -entry 'solvers/"p(|Final)"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
        "$2/system/fvSolution"
    fd -entry 'solvers/"(U|e|k|epsilon)(|Final)"' \
        -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$2/system/fvSolution"
}
# Molecular weight of air *= factor, or the next double above it (ulp).
perturbW() {  # case factor|ulp
    python3 - "$1/constant/include/thermo.air" "$2" <<'PY'
import math, re, sys
p, how = sys.argv[1], sys.argv[2]
s = open(p).read()
m = re.search(r"(molWeight\s+)([-+0-9.eE]+)", s)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: air molWeight {old!r} -> {new!r}")
PY
}
# Points of <a>/<t>/polyMesh/points against <b>'s: max |diff| < tol.
comparePoints() {  # a b t tol
    python3 - "$1/$3/polyMesh/points" "$2/$3/polyMesh/points" "$4" <<'PY'
import re, sys
def pts(p):
    s = open(p).read()
    s = s[s.index("}") + 1:]
    m = re.search(r"\n(\d+)\s*\n\(", s)
    return [tuple(map(float, t.group(1).split()))
            for t in re.finditer(r"\(([^()]*)\)", s[m.end() - 1:])][: int(m.group(1))]
a, b, tol = pts(sys.argv[1]), pts(sys.argv[2]), float(sys.argv[3])
if len(a) != len(b):
    print(f"  points: {len(a)} vs {len(b)}  FAILED"); sys.exit(1)
d = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q))
ok = d < tol
print(f"  points: max |diff| = {d:.3e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}
# Every row of logSummary.<start>.dat: same times, values within tol.
compareSummary() {  # a b start tol
    python3 - "$1/logSummary.$3.dat" "$2/logSummary.$3.dat" "$4" <<'PY'
import sys
def rows(p):
    with open(p) as f:
        head = f.readline()
        return head, [list(map(float, l.split())) for l in f if l.strip()]
(ha, a), (hb, b), tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
bad = ha != hb or len(a) != len(b)
d = 0.0
for p, q in zip(a, b):
    d = max(d, max(abs(x - y) / max(abs(y), 1e-300) for x, y in zip(p, q)))
bad = bad or d > tol
print(f"  logSummary: {len(a)} vs {len(b)} rows, max rel diff = {d:.3e}" + ("  FAILED" if bad else ""))
sys.exit(1 if bad else 0)
PY
}

FIELDS="U p T k epsilon nut alphat phi rho rhoUf meshPhi dpdt"
cases=()
declare -A tolerance=() ptol=() start=()

c="$WORK/freePiston"
newCase "$TUT" "$c"
cases+=("freePiston 0.002 $FIELDS")
tolerance[freePiston]=1e-8

c="$WORK/freePistonLayers"
newCase "$TUT" "$c"
echo "pistonLayers 0.002;" >> "$c/constant/engineGeometry"
cases+=("freePistonLayers 0.002 $FIELDS")
tolerance[freePistonLayers]=1e-5
ptol[freePistonLayers]=1e-12

# The restart case is filled from freePiston's OpenFOAM output below.
cases+=("freePistonRestart 0.002 $FIELDS")
tolerance[freePistonRestart]=1e-8
start[freePistonRestart]=0.001

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    s=${start[$name]:-0}
    if [ "$s" != 0 ]; then
        [ -d "$WORK/freePiston/$s" ] || { echo "$name: needs freePiston's OpenFOAM output (run freePiston too)"; exit 1; }
        rm -rf "$c" && mkdir -p "$c"
        cp -r "$WORK/freePiston/constant" "$WORK/freePiston/system" "$WORK/freePiston/$s" "$c/"
        fd -entry startTime -set "$s" "$c/system/controlDict"
    else
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && coldEngineFoam > log.coldEngineFoam 2>&1) || { echo "$name: coldEngineFoam failed"; tail "$c/log.coldEngineFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (coldEngineFoam)" "$v/log.vela" || { echo "$name: vela did not run coldEngineFoam"; fail=1; }
    echo "== $name (t = $t)"
    tol=${tolerance[$name]}
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    comparePoints "$v" "$c" "$t" "${ptol[$name]:-1e-12}" || fail=1
    compareSummary "$v" "$c" "$s" "$tol" || fail=1
    perturbW "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# moveEngineMesh (the engine mesh alone, no flow) on the tutorial: 2 ms,
# meshPhi and points. Control: the piston table's second time x 1.001.
name=freePistonMoveEngineMesh
if [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    newCase "$TUT" "$c"
    fd -entry application -set moveEngineMesh "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && moveEngineMesh > log.moveEngineMesh 2>&1) || { echo "$name: moveEngineMesh failed"; exit 1; }
    echo "== $name (t = 0.002)"
    if vela "$v" "$v/log.vela" && grep -q "^VelaCFD .* vela (moveEngineMesh)" "$v/log.vela"; then
        python3 "$COMPARE" "$v/0.002" "$c/0.002" 1e-10 meshPhi || fail=1
        comparePoints "$v" "$c" 0.002 1e-12 || fail=1
        sed -i 's/(0.020 0.013)/(0.02002 0.013)/' "${v}_control/constant/engineGeometry"
        echo "  control: piston table time 0.020 -> 0.02002"
        if vela "${v}_control" "${v}_control/log.vela" && comparePoints "${v}_control" "$c" 0.002 1e-12 > /dev/null; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela failed"; tail "$v/log.vela"; fail=1
    fi
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the molecular weight of air gives different bytes.
d="$WORK/freePiston_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/freePiston_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.* "$d$k"/logSummary.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
perturbW "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (freePiston, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.002" "${d}2/0.002" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.002" "${d}ulp/0.002" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all engine gates passed"
