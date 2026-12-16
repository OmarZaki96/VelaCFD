#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the surface-film inlet conditions against a real
# OpenFOAM installation: inclinedFilmNusseltHeight (deltaf) with
# inclinedFilmNusseltInletVelocity (Uf), and filmHeightInletVelocity (Uf).
# No v1912 tutorial uses them, so the gate changes the inlet of the
# reactingParcelFoam rivuletPanel tutorial (vertical panel, kinematic film,
# gas not solved; mesh from OpenFOAM's blockMesh, topoSet and
# extrudeToRegionMesh as in its Allrun.pre):
#
#   nusselt         0 -> 0.005 s: the inlet takes the Nusselt film of
#                   G = GammaMean + a sin(omega 2 pi d) kg/(m s) along the
#                   inlet, with GammaMean and a tables in time (a large
#                   enough to make G negative on part of the inlet)
#   nusseltRestart  0.0025 -> 0.005 s from OpenFOAM's 0.0025 output
#   heightVelocity  0.0025 -> 0.005 s from OpenFOAM's nusselt output, the
#                   inlet thickness fixed and the inlet velocity from the
#                   film flux (filmHeightInletVelocity, rho rhof)
#
# Compared: the film fields Uf, deltaf, phi, alpha, contactAngle:contactForce
# to 1e-6 of their largest value, the same time steps, and the film summary
# of every step to 1e-6 (as tests/film/film_validation.sh: the codes differ
# in the linear solver's round-off only).
#
# Must-fail controls: nusselt with omega changed by 0.1% (10 -> 10.01), and
# heightVelocity with the inlet velocity a plain fixedValue (frozen at its
# 0.0025 s values), must both fail.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/film/film_inlet_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/rivuletPanel" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v reactingParcelFoam), tutorials: $TUT, work dir: $WORK"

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
setControl() {  # case startTime endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nstartTime\s+[^;]*;', '\nstartTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $3;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $4;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom startTime;', s)"
}

fail=0
runOF() {
    (cd "$1" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Film summary numbers of every step (current mass, |U| and delta ranges,
# coverage), to a relative tolerance of the largest value of each.
compareSummary() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
keys = ("current mass", "min/max(mag(U))", "min/max(delta)", "coverage", "min/mean/max(T)",
        "mass phase change", "vapourisation rate", "- patch:")
def read(p):
    out = {k: [] for k in keys}
    for line in open(p):
        for k in keys:
            if line.strip().startswith(k):
                f = re.split(r"[=,]", line)[1:] if k != "- patch:" else line.split(": ")[-1:]
                out[k].append([float(x) for x in f])
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = True
for k in keys:
    if k in ("min/mean/max(T)", "mass phase change", "vapourisation rate") and not a[k] and not b[k]:
        continue  # kinematic film
    if len(a[k]) != len(b[k]) or not a[k]:
        print(f"  summary {k}: {len(a[k])} vs {len(b[k])} steps  FAILED")
        ok = False
        continue
    scale = max(max(abs(x) for x in r) for r in a[k]) or 1.0
    d = max(abs(x - y) for r, q in zip(a[k], b[k]) for x, y in zip(r, q))
    bad = d > tol * scale
    print(f"  summary {k}: max |diff| = {d:.3e} (scale {scale:.3e}, rel {d / scale:.2e}){'  FAILED' if bad else ''}")
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}
# Time directories of both runs must be the same (the same time steps).
compareTimes() {  # of-case vela-case
    local ta tb d1 d2
    ta=$(cd "$1" && ls -d [0-9]* | sort -g | tr '\n' ' ')
    tb=$(cd "$2" && ls -d [0-9]* | sort -g | tr '\n' ' ')
    if [ "$ta" != "$tb" ]; then
        echo "  time directories differ: OpenFOAM [$ta] VelaCFD [$tb]  FAILED"
        return 1
    fi
    d1=$(grep -c "^deltaT = " "$1/log.of")
    d2=$(grep -c "^deltaT = " "$2/log.vela")
    [ "$d1" = "$d2" ] || { echo "  number of time steps differs: $d1 vs $d2  FAILED"; return 1; }
    paste <(grep "^deltaT = " "$1/log.of" | awk '{print $3}') <(grep "^deltaT = " "$2/log.vela" | awk '{print $3}') |
        awk '{ d = $1 - $2; if (d < 0) d = -d; if (d > 1e-12 * $1) { bad = 1 } } END { exit bad }' ||
        { echo "  time steps differ  FAILED"; return 1; }
    echo "  time steps: $d1, identical times"
}
compareCase() {  # of-case vela-case times...
    local a=$1 b=$2 ok=1
    shift 2
    for t in "$@"; do
        python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-6 \
            Uf deltaf phi alpha contactAngle:contactForce || ok=0
    done
    compareTimes "$a" "$b" || ok=0
    compareSummary "$a/log.of" "$b/log.vela" 1e-6 || ok=0
    [ $ok = 1 ]
}
check() {  # name of-case vela-case times...
    local n=$1
    shift
    echo "== $n"
    if compareCase "$@"; then echo "$n: PASS"; else
        echo "$n: FAIL"
        fail=1
    fi
}
control() {  # name of-case vela-case times...
    local n=$1
    shift
    echo "== must-fail control: $n"
    if compareCase "$@" > "$WORK/$n.compare" 2>&1; then
        cat "$WORK/$n.compare"
        echo "control $n: the comparison passed (it must fail)  FAIL"
        fail=1
    else
        grep FAILED "$WORK/$n.compare" | head -5
        echo "control $n: detected"
    fi
}
# setInlet <case> <time> <field> <patch dictionary body>: replaces the inlet
# patch entry of a film field, keeping its value.
setInlet() {
    python3 - "$1/$2/wallFilmRegion/$3" "$4" <<'PY'
import re, sys
p, body = sys.argv[1], sys.argv[2]
s = open(p).read()
i = s.index("boundaryField")
j = re.search(r"\n\s*inlet\s*\{", s[i:]).end() + i
k = s.index("}", j)
m = re.search(r"\n(\s*value\s+(?:uniform[^;]*|nonuniform\s+List<\w+>\s*\d+\s*\([^;]*\)\s*);)", s[j:k], flags=re.S)
value = m.group(1) if m else ""
s = s[:j] + "\n" + body + ("\n" + value if "value" not in body else "") + "\n    " + s[k:]
open(p, "w").write(s)
PY
}

base="$WORK/rivuletPanel"
rm -rf "${WORK:?}/rivuletPanel"
cp -r "$TUT/lagrangian/reactingParcelFoam/rivuletPanel" "$base"
chmod -R u+w "$base"
rm -rf "${base:?}"/log.* "${base:?}/0" "${base:?}"/0.[0-9]*
cp -r "$base/0.orig" "$base/0"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrude 2>&1) || { echo "mesh preparation failed"; exit 1; }
edit "$base/system/controlDict" "re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\nfunctions\n{\n}\n', s, flags=re.S)"
mk() {  # name [from-case]: copies the base case (or another case)
    rm -rf "${WORK:?}/${1:?}"
    cp -r "${2:-$base}" "$WORK/$1"
    rm -f "${WORK:?}/${1:?}"/log.*
}
fail=0

NUSSELT='        GammaMean       table ((0 0.04) (0.005 0.06));
        a               table ((0 0.02) (0.005 0.05));
        omega           constant 10;'
mk nusselt
setInlet "$WORK/nusselt" 0 deltaf "        type            inclinedFilmNusseltHeight;
$NUSSELT"
setInlet "$WORK/nusselt" 0 Uf "        type            inclinedFilmNusseltInletVelocity;
$NUSSELT"
setControl "$WORK/nusselt" 0 0.005 0.0025
mk nusselt_vela "$WORK/nusselt"
mk omega_vela "$WORK/nusselt"
edit "$WORK/omega_vela/0/wallFilmRegion/deltaf" "s.replace('omega           constant 10;', 'omega           constant 10.01;')"
edit "$WORK/omega_vela/0/wallFilmRegion/Uf" "s.replace('omega           constant 10;', 'omega           constant 10.01;')"
runOF "$WORK/nusselt"
runVela "$WORK/nusselt_vela"
runVela "$WORK/omega_vela"
grep -q "^Evolving kinematicSingleLayer for region wallFilmRegion" "$WORK/nusselt_vela/log.vela" ||
    { echo "vela did not evolve the film"; fail=1; }
check nusselt "$WORK/nusselt" "$WORK/nusselt_vela" 0.0025 0.005

# Restarts from OpenFOAM's 0.0025 output.
mk nusseltRestart
rm -rf "${WORK:?}/nusseltRestart/0"
cp -r "$WORK/nusselt/0.0025" "$WORK/nusseltRestart/"
setControl "$WORK/nusseltRestart" 0.0025 0.005 0.0025
mk nusseltRestart_vela "$WORK/nusseltRestart"
runOF "$WORK/nusseltRestart"
runVela "$WORK/nusseltRestart_vela"
check nusseltRestart "$WORK/nusseltRestart" "$WORK/nusseltRestart_vela" 0.005

mk heightVelocity "$WORK/nusseltRestart"
rm -rf "${WORK:?}/heightVelocity/0.005"
setInlet "$WORK/heightVelocity" 0.0025 deltaf "        type            fixedValue;"
setInlet "$WORK/heightVelocity" 0.0025 Uf "        type            filmHeightInletVelocity;
        rho             rhof;"
mk heightVelocity_vela "$WORK/heightVelocity"
mk frozen_vela "$WORK/heightVelocity"
edit "$WORK/frozen_vela/0.0025/wallFilmRegion/Uf" "s.replace('type            filmHeightInletVelocity;', 'type            fixedValue;')"
runOF "$WORK/heightVelocity"
runVela "$WORK/heightVelocity_vela"
runVela "$WORK/frozen_vela"
check heightVelocity "$WORK/heightVelocity" "$WORK/heightVelocity_vela" 0.005

control omega "$WORK/nusselt" "$WORK/omega_vela" 0.0025 0.005
control frozen "$WORK/heightVelocity" "$WORK/frozen_vela" 0.005

[ $fail = 0 ] && echo "film inlet validation: PASS" || { echo "film inlet validation: FAIL"; exit 1; }
