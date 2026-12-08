#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the reacting parcel cloud and reactingParcelFoam:
# VelaCFD (the `vela` command) against a real OpenFOAM installation on the
# parcelInBox tutorial: one 100 um water droplet at 350 K in air at 473 K,
# one-way coupled, heating towards the wet-bulb temperature and evaporating
# (ReactingMultiphase parcel, RanzMarshall heat transfer, liquidEvaporation)
# for 0.5 s, while the carrier (heRhoThermo, polynomial species) stays at
# rest.
#
# The carrier's p_rgh equation of the closed box has no reference level
# (reactingParcelFoam sets none), so its velocity is round-off noise of
# 1e-10 m/s that differs between the codes; the droplet's Reynolds number
# (and through sqrt(Re) its Nusselt number) sees that noise. Hence:
#   early     the first 3 steps, written every step: droplet T, d, Cp, mass0,
#             mass fractions to 1e-8 (step 1 is exact), the cloud summary
#             to 1e-7
#   full      0.5 s: the droplet to 1e-5 (T, d, Cp, mass0, Y, position, age),
#             its velocity (~1e-8 m/s, carrier noise) to 1%; the carrier T,
#             species, p, p_rgh and rho to 1e-9; the cloud summary of every
#             step (mass, temperature, phase-change mass) to 1e-5
#   restart   restarted at 0.2 s from OpenFOAM's own output (lagrangian and
#             uniform/lagrangian state), to 0.5 s, compared as `full`
#
# Must-fail control: the early comparison is repeated with the injection
# temperature changed by 0.1% (350 -> 350.35 K) in the VelaCFD copy, and that
# comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/reacting_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
CLOUD=reactingCloud1
FIELDS="positions,age,d,T,Cp,mass0,Yliquid,YH2O(l)"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/parcelInBox" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/reactingParcelFoam/parcelInBox"
echo "== OpenFOAM: $(command -v reactingParcelFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}
setControl() {  # case endTime writeControl writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteControl\s+[^;]*;', '\nwriteControl $3;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $4;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
}

base="$WORK/parcelInBox"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }

mk() {  # name: copies the base case
    rm -rf "$WORK/$1"
    cp -r "$base" "$WORK/$1"
}
mk early
setControl "$WORK/early" 0.003 timeStep 1
mk full
setControl "$WORK/full" 0.5 adjustable 0.1

fail=0
runOF() {
    (cd "$1" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Cloud summary numbers of every step (mass, parcels, temperature, phase
# change), without the momentum lines (carrier noise), to a tolerance.
compareSummary() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def nums(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
        elif line.startswith(("ExecutionTime", "Timing", "diagonal", "DILU", "smooth", "GAMG", "PIMPLE")):
            on = False
        elif on and "momentum" not in line and "kinetic energy" not in line:
            out.append([float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line)])
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("cloud summaries differ in length: %d vs %d lines" % (len(a), len(b)))
worst = 0.0
for x, y in zip(a, b):
    if len(x) != len(y):
        sys.exit("cloud summary lines differ: %s vs %s" % (x, y))
    for u, v in zip(x, y):
        worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1e-300))
print("cloud summary: max relative difference %.3e" % worst)
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
# Carrier fields (internal values) to a relative tolerance.
compareCarrier() {  # of-time-dir vela-time-dir tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    i = s.index("internalField")
    m = re.match(r"internalField\s+uniform\s+([^;]+);", s[i:])
    if m:
        return [float(m.group(1))]
    j = s.index("(", i)
    return [float(x) for x in s[j + 1:s.index(")", j)].split()]
worst = 0.0
for f in ("T", "H2O", "air", "p", "p_rgh", "rho"):
    a, b = read(sys.argv[1] + "/" + f), read(sys.argv[2] + "/" + f)
    if len(a) == 1:
        a = a * len(b)
    if len(b) == 1:
        b = b * len(a)
    d = max(abs(x - y) / max(abs(x), 1e-300) for x, y in zip(a, b))
    print("carrier %-6s max relative difference %.3e" % (f, d))
    worst = max(worst, d)
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
compareFull() {  # name time
    local name=$1 t=$2 ok=1
    echo "-- $name, t = $t"
    python3 "$COMPARE" "$WORK/$name/$t/lagrangian/$CLOUD" "$WORK/${name}_vela/$t/lagrangian/$CLOUD" 1e-5 "$FIELDS" || ok=0
    python3 "$COMPARE" "$WORK/$name/$t/lagrangian/$CLOUD" "$WORK/${name}_vela/$t/lagrangian/$CLOUD" 1e-2 U || ok=0
    compareCarrier "$WORK/$name/$t" "$WORK/${name}_vela/$t" 1e-9 || ok=0
    compareSummary "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" 1e-5 || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

for name in early full; do
    rm -rf "$WORK/${name}_vela"
    cp -r "$WORK/$name" "$WORK/${name}_vela"
done
rm -rf "$WORK/early_control"
cp -r "$WORK/early" "$WORK/early_control"
edit "$WORK/early_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*T0\s+)350;', r'\g<1>350.35;', s)"

runOF "$WORK/early"
runOF "$WORK/full"
runVela "$WORK/early_vela"
grep -q "^VelaCFD .* vela (reactingParcelFoam)" "$WORK/early_vela/log.vela" ||
    { echo "vela did not run reactingParcelFoam"; fail=1; }
runVela "$WORK/full_vela"
runVela "$WORK/early_control"

ok=1
for t in 0.001 0.002 0.003; do
    echo "-- early, t = $t"
    python3 "$COMPARE" "$WORK/early/$t/lagrangian/$CLOUD" "$WORK/early_vela/$t/lagrangian/$CLOUD" 1e-8 "$FIELDS" || ok=0
done
compareSummary "$WORK/early/log.of" "$WORK/early_vela/log.vela" 1e-7 || ok=0
[ "$ok" = 1 ] && echo "== early: PASS" || { echo "== early: FAIL"; fail=1; }

compareFull full 0.5
grep -q "Mass transfer phase change      = [1-9]" "$WORK/full/log.of" ||
    { echo "full case: no phase change (the case does not test evaporation)"; fail=1; }

# Restart from OpenFOAM's 0.2 s output.
for c in restart restart_vela; do
    rm -rf "$WORK/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/full/0" "$WORK/full/0.2" "$WORK/full/constant" "$WORK/full/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareFull restart 0.5
a="$WORK/restart/0.5/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties"
b="$WORK/restart_vela/0.5/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties"
python3 - "$a" "$b" <<'PY' || fail=1
import re, sys
def nums(p):
    s = open(p).read()
    s = s[s.index("injectionModel"):]
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", s)]
a, b = nums(sys.argv[1]), nums(sys.argv[2])
worst = max(abs(x - y) / max(abs(x), abs(y), 1e-300) for x, y in zip(a, b)) if len(a) == len(b) else 1
print("restart OutputProperties: max relative difference %.3e" % worst)
sys.exit(0 if worst <= 1e-5 else 1)
PY

# Must-fail control.
echo "-- control (T0 350.35 K), must FAIL"
if python3 "$COMPARE" "$WORK/early/0.003/lagrangian/$CLOUD" "$WORK/early_control/0.003/lagrangian/$CLOUD" 1e-8 "$FIELDS"; then
    echo "== control: the comparison did not detect a 0.1% injection temperature change"
    fail=1
else
    echo "== control: detected (PASS)"
fi

[ "$fail" = 0 ] && echo "ALL PASS" || { echo "FAILED"; exit 1; }
