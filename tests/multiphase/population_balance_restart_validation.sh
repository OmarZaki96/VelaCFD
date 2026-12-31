#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the start-time size-group check of a population balance
# (reactingTwoPhaseEulerFoam, v1912; v2412 has the same rule). OpenFOAM's
# velocityGroup renormalises the size groups at the start when
# renormalizeAtRestart (or renormalize) is set, then requires their sum to
# be 1 within 1e-5: the volume-weighted average over the cells, and the
# minimum and maximum of the sum field, which include its BOUNDARY values.
# A restart from a developed run whose outlet (inletOutlet) has inflow faces
# holds inletValue 0 there for every group, so the sum is 0 on those faces
# and OpenFOAM stops, renormalised or not. VelaCFD skipped the check when
# renormalising and checked cells only, so it ran such restarts.
#
# The case: the bubbleColumnPolydisperse tutorial, one step of 1e-3 s from
# the setFields start in OpenFOAM v1912 (which writes the size groups), then
# restarted from there:
#   zeroOutlet  every group's outlet value set to 0, renormalizeAtRestart yes:
#               both codes must stop with the size-group message
#   renorm      the groups' cell values scaled by 1.01 (the sum 1.01), the
#               outlet zeroGradient, renormalizeAtRestart yes: both codes run one step, the size
#               groups, d.air, U and alpha to 1e-8 (VelaCFD gives ~1e-12)
#   norenorm    as renorm without renormalizeAtRestart: both must stop
#   renormOutlet as renorm with the outlet values OpenFOAM wrote (they add to
#               0.99997 and are not renormalised): both must stop
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/multiphase/population_balance_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "population_balance_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: population_balance_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_POPBAL_RESTART_TOL:-1e-8}
command -v reactingTwoPhaseEulerFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (reactingTwoPhaseEulerFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/reactingTwoPhaseEulerFoam/RAS/bubbleColumnPolydisperse" ]; then
        TUT="$d/multiphase/reactingTwoPhaseEulerFoam/RAS/bubbleColumnPolydisperse"
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# py <python code> <args...>: small file edits.
py() { python3 -c "$@"; }

base="$WORK/base"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.*
(cd "$base" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 &&
    topoSet > log.topoSet 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "case generation failed"; exit 1; }
py '
import re, sys
p = sys.argv[1] + "/system/controlDict"; s = open(p).read()
for k, v in [("deltaT", "1e-3"), ("endTime", "0.001"), ("writeControl", "timeStep"),
             ("writeInterval", "1"), ("writePrecision", "17"), ("timePrecision", "8"),
             ("writeFormat", "ascii"), ("writeCompression", "off"), ("adjustTimeStep", "no")]:
    s, n = re.subn(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
    if not n:
        s = s.replace("\nendTime", "\n%s %s;\nendTime" % (k, v), 1)
s = re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
open(p, "w").write(s)
p = sys.argv[1] + "/system/fvSolution"; s = open(p).read()
s = re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[^;]+;", "relTol 0;", s)
open(p, "w").write(s)
' "$base"
(cd "$base" && reactingTwoPhaseEulerFoam > log.start 2>&1) || { echo "OpenFOAM start run failed"; tail "$base/log.start"; exit 1; }
[ -f "$base/0.001/f0.air.bubbles" ] || { echo "OpenFOAM wrote no size groups at 0.001"; exit 1; }

# mk <name> <python edit of the 0.001 size groups and fvSolution, d = case dir>
mk() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    mkdir "$c"
    cp -r "$base/constant" "$base/system" "$base/0.001" "$c/"
    rm -rf "$c/0.001/uniform/functionObjects"
    py "$2" "$c"
    py '
import re, sys
p = sys.argv[1] + "/system/controlDict"; s = open(p).read()
s = re.sub(r"\nendTime\s+[^;]*;", "\nendTime 0.002;", s)
s = re.sub(r"\nstartFrom\s+[^;]*;", "\nstartFrom latestTime;", s)
open(p, "w").write(s)
' "$c"
}
renormOn='
import re, sys
p = sys.argv[1] + "/system/fvSolution"; s = open(p).read()
s, n = re.subn(r"(\n\s*bubbles\s*\{)", r"\1\n        renormalizeAtRestart yes;", s, count=1)
assert n
open(p, "w").write(s)
'
zeroOutlet='
import glob, re, sys
for p in glob.glob(sys.argv[1] + "/0.001/f[0-9]*.air.bubbles"):
    s = open(p).read(); i = s.index("boundaryField"); j = s.index("outlet", i)
    k = s.index("{", j); e = s.index("}", k)
    body = re.sub(r"value\s+(uniform\s+[^;]*|nonuniform[^;]*);", "value uniform 0;", s[k:e], flags=re.S)
    assert "value uniform 0;" in body, p
    s = s[:k] + body + s[e:]
    open(p, "w").write(s)
'
scale='
import glob, re, sys
for p in glob.glob(sys.argv[1] + "/0.001/f[0-9]*.air.bubbles"):
    s = open(p).read(); i = s.index("internalField"); j = s.index(";", i)
    m = re.match(r"internalField\s+uniform\s+(\S+)", s[i:j])
    if m:
        s = s[:i] + "internalField uniform %.17g" % (float(m.group(1)) * 1.01) + s[j:]
    else:
        a = s.index("(", i); b = s.index(")", a)
        v = " ".join("%.17g" % (float(x) * 1.01) for x in s[a + 1:b].split())
        s = s[:a + 1] + "\n" + v + "\n" + s[b:]
    open(p, "w").write(s)
'
# The outlet values OpenFOAM wrote add to 0.99997 (inletOutlet values are
# not renormalised, and 3e-5 fails the check), so the scaled cases make the
# outlet zeroGradient: its values then follow the cells.
outletZG='
import glob, sys
for p in glob.glob(sys.argv[1] + "/0.001/f[0-9]*.air.bubbles"):
    s = open(p).read(); i = s.index("boundaryField"); j = s.index("outlet", i)
    k = s.index("{", j); e = s.index("}", k)
    s = s[:k] + "{\n        type zeroGradient;\n    " + s[e:]
    open(p, "w").write(s)
'
mk zeroOutlet "$renormOn
$zeroOutlet"
mk renorm "$renormOn
$outletZG
$scale"
mk norenorm "$outletZG
$scale"
# As renorm, but the outlet keeps OpenFOAM's values (sum 0.99997): both stop.
mk renormOutlet "$renormOn
$scale"

fail=0
MSG="must add to"
for name in zeroOutlet norenorm renormOutlet; do
    c="$WORK/$name"
    cp -r "$c" "$c.of"
    of=0; vl=0
    (cd "$c.of" && reactingTwoPhaseEulerFoam > log.of 2>&1) || of=$?
    "$BUILD/vela" -case "$c" > "$c/log.vela" 2>&1 || vl=$?
    if [ "$of" -eq 0 ] || ! grep -q "$MSG" "$c.of/log.of"; then
        echo "== $name: OpenFOAM did not stop with the size-group message (exit $of)"; fail=1; continue
    fi
    if [ "$vl" -eq 0 ] || ! grep -q "$MSG" "$c/log.vela"; then
        echo "== $name: FAIL: OpenFOAM stops (size groups do not add to unity) but VelaCFD exit $vl"
        tail -3 "$c/log.vela"; fail=1; continue
    fi
    echo "== $name: PASS (both stop on the size-group sum)"
done

c="$WORK/renorm"
cp -r "$c" "$c.of"
(cd "$c.of" && reactingTwoPhaseEulerFoam > log.of 2>&1) || { echo "== renorm: OpenFOAM failed"; tail "$c.of/log.of"; exit 1; }
"$BUILD/vela" -case "$c" > "$c/log.vela" 2>&1 || { echo "== renorm: VelaCFD failed"; tail "$c/log.vela"; exit 1; }
names="U.air U.water alpha.air d.air p_rgh $(for i in $(seq 0 21); do printf 'f%d.air.bubbles ' "$i"; done)"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$c.of/0.002" "$c/0.002" "$TOL" $names; then
    echo "== renorm: PASS"
else
    echo "== renorm: FAIL"; fail=1
fi
# Must-fail control: the renormalised run must differ from an unscaled start.
ctl="$WORK/control"
rm -rf "${ctl:?}"
cp -r "$WORK/renorm" "$ctl"
# Renormalisation removes a uniform scale, so the control uses a non-uniform
# one: group 0 only.
rm -rf "${ctl:?}/0.001" "${ctl:?}/0.002"
cp -r "$base/0.001" "$ctl/"
py "$outletZG" "$ctl"
py "${scale//f\[0-9\]\*/f0}" "$ctl"
"$BUILD/vela" -case "$ctl" > "$ctl/log.vela" 2>&1 || { echo "control: VelaCFD failed"; tail "$ctl/log.vela"; exit 1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$c.of/0.002" "$ctl/0.002" "$TOL" $names > /dev/null 2>&1; then
    echo "== must-fail control: PASSED the comparison (group 0 scaled by 1.01 before renormalising)"; fail=1
else
    echo "== must-fail control: detected (as required)"
fi
exit $fail
