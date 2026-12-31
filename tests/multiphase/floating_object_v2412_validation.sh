#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 floatingObject forms (interFoam,
# rigidBodyMotion, Crank-Nicolson 0.5, open atmosphere):
#  - accelerationRelaxation is a Function1 of time (here a table that holds
#    the body for three steps, then relaxes by 0.7), evaluated at the new
#    time of the motion state;
#  - every Crank-Nicolson ddt0 (fields, ddtCorr's U and phi, ddt(rho,U),
#    the mesh flux) is advanced at the first call of a step only (v1912
#    advances it on every call);
#  - v2412's VoF alphaEqn.H takes the high-order flux of phi and alpha1,
#    not the Crank-Nicolson phiCN and alpha blend;
#  - movingWallVelocity takes the old face centres as face::centre of the
#    old points (all versions): at rest it gives a round-off wall velocity
#    whose pcorr flux decides inflow or outflow at the open atmosphere in
#    the first step.
#
# Case: the floatingObject RAS tutorial as CI installs it (v1912), with the
# v2412 banner, the relaxation table, converged linear solvers and 6 fixed
# steps of 0.01 s. Compared with what OpenFOAM v2412 computed for the same
# case, stored in tests/multiphase/data/floatingObjectV2412 (13 digits,
# fields and the body state).
# Must-fail control: a constant accelerationRelaxation 0.7 (the v1912
# tutorial's) must differ.
# The same case with the v2212 banner (the Function1 form dates from ESI
# v2112; v2212 tutorials give the table), against OpenFOAM v2212's results
# in tests/multiphase/data/floatingObjectV2212 (MAKE_REFERENCE=v2212 with
# OpenFOAM v2212 sourced rewrites them).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced (and FOAM_TUTORIALS pointing
# at the v1912 tutorials) rewrites the stored reference.
#
# Usage: tests/multiphase/floating_object_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "floating_object_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: floating_object_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/floatingObjectV2412"
VER=v2412
if [ "${MAKE_REFERENCE:-}" = v2212 ]; then VER=v2212; REF="$HERE/data/floatingObjectV2212"; MAKE_REFERENCE=1; fi
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=5e-8
T_END=0.06
COMPARED="U p_rgh alpha.water k"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/floatingObject" ] &&
        { TUT="$d/multiphase/interFoam/RAS/floatingObject"; break; }
done
[ -n "$TUT" ] || { echo "SKIP: no floatingObject tutorial (set FOAM_TUTORIALS)"; exit 0; }

# makeCase dir relaxation(table|constant) tool-prefix
makeCase() {
    local c=$1 relax=$2 tool=$3
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0.orig" "$TUT/constant" "$TUT/system" "$c/"
    chmod -R u+w "$c"
    python3 - "$c" "$relax" "$T_END" "${4:-$VER}" <<'PY'
import re, sys
c, relax, tEnd, ver = sys.argv[1:5]
banner = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "| Version:  %s                                                            |\n" % ver +
          "\\*---------------------------------------------------------------------------*/\n")
p = c + "/system/controlDict"
s = open(p).read()
s = s[s.index("FoamFile"):]
s = re.sub(r"(?ms)^functions.*", "", s)
for k, v in (("endTime", tEnd), ("deltaT", "0.01"), ("writeControl", "timeStep"), ("writeInterval", "6"),
             ("writePrecision", "17"), ("adjustTimeStep", "no")):
    s = re.sub(r"(?m)^%s\s+[^;]*;" % k, "%s %s;" % (k, v), s)
open(p, "w").write(banner + s)
p = c + "/system/fvSolution"
s = open(p).read()
s = re.sub(r"tolerance\s+[0-9.eE+-]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[0-9.eE+-]+;", "relTol 0;", s)
open(p, "w").write(s)
p = c + "/constant/dynamicMeshDict"
s = open(p).read()
s = re.sub(r"mass\s+#eval\{[^}]*\};", "mass 15;", s)  # 500*0.3*0.2*0.5
s = re.sub(r"\(\$Lx \$Ly \$Lz\)", "(0.3 0.2 0.5)", s)
s = re.sub(r"(?m)^\s*(Lx|Ly|Lz)\s+[^;]*;\s*$", "", s)
s = re.sub(r"(?m)^\s*rho\s+500;\s*$", "", s)  # the body density (only in mass's #eval)
if relax == "table":
    s = re.sub(r"accelerationRelaxation\s+0\.7;",
               "accelerationRelaxation table ((0 0) (0.0299999 0) (0.03 0.7));", s)
open(p, "w").write(s)
PY
    grep -q "^| Version:  ${4:-$VER}" "$c/system/controlDict" || { echo "$c: banner not set"; exit 1; }
    if [ "$relax" = table ]; then
        grep -q "accelerationRelaxation table" "$c/constant/dynamicMeshDict" ||
            { echo "$c: relaxation table not set"; exit 1; }
    fi
    (cd "$c" && $tool blockMesh > log.blockMesh 2>&1 && $tool topoSet > log.topoSet 2>&1 &&
        $tool subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1 && rm -rf 0 && cp -r 0.orig 0 &&
        $tool setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
}

# The body state (q, qDot, qDdot) of two rigidBodyMotionState files, relative
# to the largest entry.
compareState() {
    python3 - "$1" "$2" "$TOL" <<'PY'
import re, sys
def rd(p):
    s = open(p).read()
    out = {}
    for k in ("q", "qDot", "qDdot"):
        m = re.search(r"(?m)^%s\s+(\d+)\s*([({])([^)}]*)[)}]" % k, s)
        v = [float(x) for x in m.group(3).split()]
        out[k] = v * int(m.group(1)) if m.group(2) == "{" else v  # "2 { 0 }": uniform
    return out
a, b, tol = rd(sys.argv[1]), rd(sys.argv[2]), float(sys.argv[3])
ok = True
for k in a:
    sc = max(max(abs(x) for x in b[k]), 1e-300)
    d = max(abs(x - y) for x, y in zip(a[k], b[k])) / sc
    print("  body %s: rel %.3e%s" % (k, d, "" if d <= tol else "  FAILED"))
    ok = ok and d <= tol
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    makeCase "$WORK/ref" table ""
    (cd "$WORK/ref" && interFoam > log.interFoam 2>&1) || { tail -20 "$WORK/ref/log.interFoam"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $COMPARED; do cp "$WORK/ref/$T_END/$f" "$REF/"; done
    cp "$WORK/ref/$T_END/uniform/rigidBodyMotionState" "$REF/"
    # 13 significant digits are enough at the gate's tolerance.
    # shellcheck disable=SC2086
    python3 - "$REF" $COMPARED <<'PY'
import re, sys
num = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+[eE][-+]?\d+")
for f in sys.argv[2:]:
    p = sys.argv[1] + "/" + f
    s = open(p).read()
    i = s.index("internalField")
    open(p, "w").write(s[:i] + num.sub(lambda m: "%.13g" % float(m.group(0)), s[i:]))
PY
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
runVela() {
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^OpenFOAM v2412 forms (controlDict header)" "$1/log.vela" ||
        { echo "$1: the log does not name the v2412 forms"; return 1; }
}

echo "== relaxation table: Vela against the stored OpenFOAM v2412 results"
makeCase "$WORK/table" table "$BUILD/vela"
if runVela "$WORK/table"; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/table/$T_END" "$REF" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
    compareState "$WORK/table/$T_END/uniform/rigidBodyMotionState" "$REF/rigidBodyMotionState" || fail=1
else
    fail=1
fi

echo "== must-fail control: constant accelerationRelaxation 0.7"
makeCase "$WORK/constant" constant "$BUILD/vela"
if runVela "$WORK/constant"; then
    if compareState "$WORK/constant/$T_END/uniform/rigidBodyMotionState" "$REF/rigidBodyMotionState" \
        > "$WORK/constant/compare.log" 2>&1; then
        cat "$WORK/constant/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    fail=1
fi

echo "== v2212 banner, relaxation table: Vela against the stored OpenFOAM v2212 results"
REF2="$HERE/data/floatingObjectV2212"
makeCase "$WORK/v2212" table "$BUILD/vela" v2212
if (cd "$WORK/v2212" && "$BUILD/vela" -strict > log.vela 2>&1); then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/v2212/$T_END" "$REF2" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
    compareState "$WORK/v2212/$T_END/uniform/rigidBodyMotionState" "$REF2/rigidBodyMotionState" || fail=1
else
    echo "$WORK/v2212: vela failed"; tail -20 "$WORK/v2212/log.vela"; fail=1
fi

[ $fail = 0 ] && echo "PASS: floatingObjectV2412" || { echo "FAIL: floatingObjectV2412"; exit 1; }
