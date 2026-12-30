#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of XiEngineFoam: VelaCFD (the `vela` command) against a
# real OpenFOAM installation, on the XiEngineFoam tutorial kivaTest (KIVA
# mesh converted by kivaToFoam, layered engine mesh, crankConRod engine
# time in crank-angle degrees, heheuPsiThermo, b-Xi flame model, kEpsilon):
#   - kivaTest: the tutorial from -180 to -170 CA-deg (40 steps);
#   - kivaTestIgnition: the ignition site fires at -178 CA-deg for 20
#     degrees, so the flame kernel grows during the run (b, Xi, Su, Tu);
#   - kivaTestRestart: restarted from OpenFOAM's -175 output to -170;
#   - kivaTestFunctions: the tutorial's coded and momentum function objects
#     in crank-angle time (see below).
# The tutorial's coded function object (a smaller deltaT from -15 CA-deg)
# and its momentum function object are removed. The mixture fraction ft is
# uniform, so the limiter of its limitedLinear01 entry in the multivariate
# selection is decided by round-off (differences of 1e-17 between
# neighbours) and the smallest limiter over the fields wins: the gate gives
# ft upwind in that selection (limiter 0, so the selection is upwind; the
# limited multivariate weights are gated by the XiFoam validation). The
# cases solve to 1e-14
# (relTol 0). Fields, the moved points and every row of
# logSummary.<start>.dat are compared. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the molecular weight
# of the oxidant changed by 0.1% in the VelaCFD copy, and must FAIL.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: xi_engine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v XiEngineFoam >/dev/null || { echo "OpenFOAM is not sourced (XiEngineFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/XiEngineFoam/kivaTest" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/XiEngineFoam/kivaTest"
echo "== OpenFOAM: $(command -v XiEngineFoam), tutorial: $TUT, work dir: $WORK"

# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest (kivaTestFunctions has function objects).
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # dst
    rm -rf "$1"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1"/logSummary.* "$1"/constant/polyMesh
    (cd "$1" && kivaToFoam -file otape17 > log.kivaToFoam 2>&1) || { echo "$1: kivaToFoam failed"; exit 1; }
    fd -entry functions -remove "$1/system/controlDict"
    fd -entry writePrecision -set 17 "$1/system/controlDict"
    fd -entry writeFormat -set ascii "$1/system/controlDict"
    fd -entry endTime -set -170 "$1/system/controlDict"
    fd -entry writeInterval -set 5 "$1/system/controlDict"
    sed -i 's/^\( *\)ft  *limitedLinear01 1;/\1ft  upwind;/' "$1/system/fvSchemes"
    grep -q "ft  upwind;" "$1/system/fvSchemes" || { echo "$1: could not set ft upwind"; exit 1; }
    local k
    for k in p pFinal rho rhoFinal '"(U|Xi|hau|eau|ft|b|ha|ea|k|epsilon)"' '"(U|ft|Xi|hau|eau|b|ha|ea|k|epsilon)Final"'; do
        fd -entry "solvers/$k" -remove "$1/system/fvSolution"
    done
    fd -entry 'solvers/"(p|rho)(|Final)"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
        "$1/system/fvSolution"
    fd -entry 'solvers/"(U|Xi|hau|eau|ft|b|ha|ea|k|epsilon)(|Final)"' \
        -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$1/system/fvSolution"
}
# Molecular weight of the oxidant *= factor.
perturbW() {  # case factor
    python3 - "$1/constant/thermophysicalProperties" "$2" <<'PY'
import re, sys
p, f = sys.argv[1], float(sys.argv[2])
s = open(p).read()
o = s.index("oxidant")
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, o)
old = float(m.group(2))
open(p, "w").write(s[: m.start(2)] + repr(old * f) + s[m.end(2):])
print(f"  control: oxidant molWeight {old!r} -> {old * f!r}")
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

FIELDS="U p T Tu b Xi Su St ft k epsilon nut alphat phi rho rhoUf meshPhi dpdt"
cases=()
declare -A tolerance=() toleranceGpu=() start=()

newCase "$WORK/kivaTest"
cases+=("kivaTest -170 $FIELDS")
tolerance[kivaTest]=1e-8

c="$WORK/kivaTestIgnition"
newCase "$c"
fd -entry 'ignitionSites/0/start' -set -178 "$c/constant/combustionProperties" 2>/dev/null ||
    sed -i 's/start *-15;/start           -178;/' "$c/constant/combustionProperties"
grep -q "start *-178;" "$c/constant/combustionProperties" || { echo "could not move the ignition"; exit 1; }
cases+=("kivaTestIgnition -170 $FIELDS")
tolerance[kivaTestIgnition]=1e-8
# GPU builds compare this case at 3e-6: the first step after ignition
# amplifies round-off, so scaling the mesh points by 1+1e-12 moves OpenFOAM
# v1912's own fields by up to 1.1e-5 (Xi, St) and its logSummary by 4.4e-6
# at -170 (1+1e-13: 1.6e-6 and 4.1e-7). An RTX 4090 run (2026-12-30) was
# 7.5e-7 off in the fields and 1.4e-6 in logSummary. CPU builds keep 1e-8.
toleranceGpu[kivaTestIgnition]=3e-6

# The restart case is filled from kivaTest's OpenFOAM output below.
cases+=("kivaTestRestart -170 $FIELDS")
tolerance[kivaTestRestart]=1e-8
start[kivaTestRestart]=-175

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    s=${start[$name]:--180}
    if [ "$s" != -180 ]; then
        [ -d "$WORK/kivaTest/$s" ] || { echo "$name: needs kivaTest's OpenFOAM output (run kivaTest too)"; exit 1; }
        rm -rf "$c" && mkdir -p "$c"
        cp -r "$WORK/kivaTest/constant" "$WORK/kivaTest/system" "$WORK/kivaTest/$s" "$c/"
        fd -entry startTime -set "$s" "$c/system/controlDict"
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && XiEngineFoam > log.XiEngineFoam 2>&1) || { echo "$name: XiEngineFoam failed"; tail "$c/log.XiEngineFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (XiEngineFoam)" "$v/log.vela" || { echo "$name: vela did not run XiEngineFoam"; fail=1; }
    echo "== $name (t = $t)"
    tol=${tolerance[$name]}
    grep -q "(cuda backend)" "$v/log.vela" && tol=${toleranceGpu[$name]:-$tol}
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    comparePoints "$v" "$c" "$t" 1e-12 || fail=1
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

# kivaTestFunctions: the tutorial's own function objects, which run in
# crank-angle time: its coded object cutting the step to 0.025 CA-deg
# (Time::setDeltaT through userTimeToTime; from -170.6 here, not -15) and
# momentum. OpenFOAM v1912 as packaged cannot compile coded objects, and a
# restart is not a reference (v1912 restarted at -170.5 differs from its
# own continuous run by 4e-6), so the gate checks the steps VelaCFD takes
# (38 of 0.25, then 20 of 0.025 from -170.5) and its fields at -170.5
# against OpenFOAM run without the coded object. (Checked once by hand
# against v1912 with an equivalent compiled function object: 2e-11 at
# -170.) momentum keeps only its table: the cylindrical settings and the
# field switches, which v1912 ignores without cylindrical, are dropped.
name=kivaTestFunctions
if [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    newCase "$c"
    fd -entry writeInterval -set 0.5 "$c/system/controlDict"
    python3 - "$TUT/system/controlDict" "$c/system/controlDict" <<'PY'
import re, sys
src, dst = sys.argv[1], sys.argv[2]
t = open(src).read()
i = t.index("functions")
j = t.index("{", i)
depth = 0
for k in range(j, len(t)):
    depth += {"{": 1, "}": -1}.get(t[k], 0)
    if depth == 0:
        break
block = t[i : k + 1].replace(">= -15.0", ">= -170.6")
if ">= -170.6" not in block:
    sys.exit("could not move the coded time-step change")
d = open(dst).read()
d = re.sub(r"\n// \*+ //\s*$", "\n" + block + "\n", d)
open(dst, "w").write(d)
PY
    cp "$TUT/system/momentum" "$c/system/momentum"
    python3 - "$c/system/momentum" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"\n\s*origin\s+\([^)]*\);", "\n", s)
s = re.sub(r"\n\s*rotation\s*\{[^}]*\}", "\n", s)
s = re.sub(r"\n\s*(writeMomentum|writePosition|writeVelocity|cylindrical)\s+\w+;", "\n", s)
open(p, "w").write(s)
PY
    v="$WORK/${name}_vela"
    o="$WORK/${name}_openfoam"
    rm -rf "$v" "${v}_control" "$o"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    cp -r "$c" "$o"
    fd -entry functions/timeStep -remove "$o/system/controlDict"
    fd -entry endTime -set -170.5 "$o/system/controlDict"
    (cd "$o" && LD_PRELOAD="$PRELOAD" XiEngineFoam > log.XiEngineFoam 2>&1) || { echo "$name: XiEngineFoam failed"; exit 1; }
    checkSteps() {  # vela-log
        python3 - "$1" <<'PY'
import re, sys
a = [float(x) for x in re.findall(r"^Crank angle = ([-0-9.eE+]+)", open(sys.argv[1]).read(), re.M)]
want = [-180 + 0.25 * (i + 1) for i in range(38)] + [-170.5 + 0.025 * (i + 1) for i in range(20)]
d = max(abs(x - y) for x, y in zip(a, want)) if len(a) == len(want) else float("inf")
ok = d < 1e-9
print(f"  steps: {len(a)} (want {len(want)}), max |angle diff| = {d:.1e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
    }
    if vela "$v" "$v/log.vela"; then
        echo "== $name (t = -170.5)"
        checkSteps "$v/log.vela" || fail=1
        [ -f "$v/postProcessing/momentum/-180/momentum.dat" ] || { echo "  no momentum table"; fail=1; }
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$v/-170.5" "$o/-170.5" 1e-8 $FIELDS || fail=1
        comparePoints "$v" "$o" -170.5 1e-12 || fail=1
        perturbW "${v}_control" 1.001
        if ! vela "${v}_control" "${v}_control/log.vela"; then
            echo "$name: control run failed"; fail=1
        elif python3 "$COMPARE" "${v}_control/-170.5" "$o/-170.5" 1e-8 $FIELDS > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela failed"; tail "$v/log.vela"; fail=1
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all XiEngineFoam gates passed"
