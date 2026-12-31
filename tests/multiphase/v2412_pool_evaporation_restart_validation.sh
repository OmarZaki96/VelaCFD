#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a restart of OpenFOAM v2412's icoReactingMultiphaseInterFoam
# from an evaporating state. The case is the heated pool of
# v2412_pool_evaporation_validation.sh (data/v2412PoolEvaporation/case: water
# under air and vapour, a box open at the top) with Lee evaporation switched
# on (Tactivate 372). OpenFOAM v2412 ran it from rest to 1 s, where the
# surface evaporates and vapour leaves and enters through the top; its fields
# at 1 s are stored (data/v2412PoolEvaporationRestart/start, 17 digits). The
# gate restarts from them for 3 steps of 4 ms with tight linear solvers
# (tolerance 1e-14, relTol 0), and compares with v2412's restart from the
# same fields (ref/: 1.012 s).
#
# The stored top value of vapour.gas is replaced by "uniform 0.4", as a
# restart file can hold any value there (written with the inletOutlet
# fraction of an earlier flux). Two v2412 rules are tested:
# - MultiComponentPhaseModel::calculateVolumeFractions builds each specie's
#   volume fraction X = W Y/W_i and evaluates its boundary, but then, on
#   every patch where Y fixes its value (fixedValue, calculated, mixed,
#   inletOutlet), sets X's boundary to W Y/W_i from Y's own boundary value:
#   the value read from the file. The first step's species limiter and
#   inflow flux use it. Vela evaluated it (vapour 3e-3 off after one step,
#   1.5e-2 on the poolEvaporation tutorial restarted at 57 s).
# - heThermo::kappa() is the current Cp times the thermal diffusivity
#   alpha = kappa/Cp stored at the last thermo update (after the previous
#   energy solve), so the energy equation sees the conductivity of the
#   composition before this step's species solve. Vela evaluated kappa at
#   the current composition (T 4e-5 K off per step in the evaporating gas).
#
# Case "negC" (OpenFOAM v2606): the same pool from rest with a negative Lee
# coefficient (C -40, Tactivate 373.5, the left wall zeroGradient), 3 steps
# of 1 ms, against stored v2606 results (ref2606/). v2606 changed the sign
# of Lee's implicit heat coefficient for C < 0 (KSp = +coeff/Tact
# pos(Tact - T); v2412: -coeff/Tact); Vela used v2412's (T 0.1 off).
# Must-fail control: the case's banner v2606 -> v2412.
#
# T, U, p_rgh, alpha.liquid, vapour.gas and dmdt.liquidToGas must agree
# within 1e-10 of their largest reference value (Vela: T 6e-14, U 3e-11,
# vapour 2e-11; OpenFOAM against itself on a mesh scaled by 1 + 1e-12:
# T 3e-15, U 9e-12, vapour 3e-12).
# Must-fail controls: the stored top value of vapour.gas 0.4 -> 0.404 (the
# file value must count), and Lee's C 40 -> 40.4.
# Determinism: a second run writes identical bytes.
#
# The left wall's coded h is compiled and run: VELA_ALLOW_SYSTEM_OPERATIONS=1.
# MAKE_REFERENCE_2606=1 with OpenFOAM v2606 sourced rewrites ref2606/.
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced (as a user other than root:
# v2412 refuses to compile coded entries as root) rewrites ref/ from the
# stored start; MAKE_START=1 also reruns v2412 from rest to 1 s first.
#
# Usage: tests/multiphase/v2412_pool_evaporation_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_pool_evaporation_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_pool_evaporation_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
CASE="$HERE/data/v2412PoolEvaporation/case"
DATA="$HERE/data/v2412PoolEvaporationRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
START=1
END=1.012
STARTFIELDS="T U air.gas alpha.gas alpha.liquid dmdt.liquidToGas p p_rgh phi rho vapour.gas"
REFFIELDS="T U p_rgh alpha.liquid vapour.gas dmdt.liquidToGas"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
export VELA_ALLOW_SYSTEM_OPERATIONS=1

# evaporating dir: the stored case with Lee evaporation on
evaporating() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$CASE/system" "$CASE/constant" "$CASE/0.orig" "$1/"
    sed -i 's/Tactivate   500;/Tactivate   372;/' "$1/constant/phaseProperties"
}

# restart controls dir: tight linear solvers, fixed 4 ms steps to END, no
# function objects
restartControls() {
    python3 - "$1" "$END" << 'EOF'
import re, sys
d, end = sys.argv[1:3]
p = d + "/system/fvSolution"
s = open(p).read()
s = re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[^;]+;", "relTol 0;", s)
s = re.sub(r"maxIter\s+[^;]+;", "maxIter 5000;", s)
open(p, "w").write(s)
p = d + "/system/controlDict"
s = open(p).read()
for k, v in [("startFrom", "latestTime"), ("endTime", end), ("deltaT", "4e-3"),
             ("writeControl", "timeStep"), ("writeInterval", "1"), ("writePrecision", "17")]:
    s, n = re.subn(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
    assert n == 1, k
s = re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
open(p, "w").write(s)
EOF
}

# fresh dir tool: the restart case, meshed with the given runner
fresh() {
    local d=$1 tool=$2 f
    evaporating "$d"
    (cd "$d" && $tool blockMesh > log.blockMesh 2>&1)
    mkdir -p "$d/$START/uniform"
    for f in $STARTFIELDS; do gunzip -c "$DATA/start/$f.gz" > "$d/$START/$f"; done
    gunzip -c "$DATA/start/uniform/time.gz" > "$d/$START/uniform/time"
    python3 - "$d/$START/vapour.gas" << 'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("\n    top\n")
j = s.index("value", i)
k = s.index(";", j)
open(p, "w").write(s[:j] + "value           uniform 0.4" + s[k:])
EOF
    restartControls "$d"
}

NEGEND=0.003
# negc dir tool: the pool from rest with C -40, Tactivate 373.5, the left
# wall zeroGradient and a v2606 banner, meshed and set with the given runner
negc() {
    local d=$1 tool=$2
    evaporating "$d"
    python3 - "$d" "$NEGEND" << 'EOF'
import glob, os, re, sys
d, end = sys.argv[1:3]
p = d + "/constant/phaseProperties"
s = open(p).read()
s = s.replace("C           40;", "C           -40;").replace("Tactivate   372;", "Tactivate   373.5;")
open(p, "w").write(s)
p = d + "/0.orig/T"
s = open(p).read()
i = s.index("\n    left\n")
j = s.index("\n    {", i)
k = s.index("\n    right\n", j)
s = s[:j] + "\n    {\n        type            zeroGradient;\n    }" + s[k:]
open(p, "w").write(s)
p = d + "/system/controlDict"
s = open(p).read()
for k, v in [("endTime", end), ("writeInterval", "3")]:
    s, n = re.subn(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
    assert n == 1, k
s = re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
open(p, "w").write(s)
for f in glob.glob(d + "/*/*"):
    if os.path.isfile(f):
        s = open(f).read()
        open(f, "w").write(s.replace("Version:  v2412", "Version:  v2606"))
EOF
    (cd "$d" && $tool blockMesh > log.blockMesh 2>&1 && cp -r 0.orig 0 && $tool setFields > log.setFields 2>&1)
}

if [ "${MAKE_REFERENCE_2606:-}" = 1 ]; then
    c="$WORK/reference2606"
    negc "$c" ""
    (cd "$c" && icoReactingMultiphaseInterFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref2606"
    mkdir -p "$DATA/ref2606"
    for f in $REFFIELDS; do gzip -9nc "$c/$NEGEND/$f" > "$DATA/ref2606/$f.gz"; done
    echo "reference written to $DATA/ref2606"
    exit 0
fi

if [ "${MAKE_START:-}" = 1 ]; then
    c="$WORK/develop"
    evaporating "$c"
    sed -i 's/^endTime .*/endTime         1;/; s/^writeInterval .*/writeInterval   1000;/' "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp -r 0.orig 0 && setFields > log.setFields 2>&1 &&
        icoReactingMultiphaseInterFoam > log.run 2>&1)
    rm -rf "${DATA:?}/start"
    mkdir -p "$DATA/start/uniform"
    for f in $STARTFIELDS; do gzip -9nc "$c/$START/$f" > "$DATA/start/$f.gz"; done
    gzip -9nc "$c/$START/uniform/time" > "$DATA/start/uniform/time.gz"
    echo "start written to $DATA/start"
fi
if [ "${MAKE_REFERENCE:-}" = 1 ] || [ "${MAKE_START:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c" ""
    (cd "$c" && icoReactingMultiphaseInterFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in $REFFIELDS; do gzip -9nc "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref/$END"
for f in $REFFIELDS; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$END/$f"; done
mkdir -p "$ref/neg/$NEGEND"
for f in $REFFIELDS; do gunzip -c "$DATA/ref2606/$f.gz" > "$ref/neg/$NEGEND/$f"; done

run() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
}

compare() {  # case-dir
    local ok=0 t="$1/$END" r="$ref/$END" f
    for f in $REFFIELDS; do python3 "$FIELDS" "$t" "$r" 1e-10 "$f" || ok=1; done
    return $ok
}

fail=0
echo "== evaporating pool restarted at 1 s (icoReactingMultiphaseInterFoam), 3 steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c" "$VELA"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d" "$VELA"
run "$d"
same=1
for f in $REFFIELDS; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
control() {
    local label=$1 expr=$2 f=$3 ctl="$WORK/control"
    fresh "$ctl" "$VELA"
    cp "$ctl/$f" "$WORK/control.orig"
    sed -i "$expr" "$ctl/$f"
    if cmp -s "$ctl/$f" "$WORK/control.orig"; then
        echo "must-fail control ($label): the edit changed nothing in $f"
        fail=1
        return
    fi
    run "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "stored top vapour value 0.404" 's/value           uniform 0.4;/value           uniform 0.404;/' "$START/vapour.gas"
control "Lee C 40.4" 's/C           40;/C           40.4;/' constant/phaseProperties

comparen() {  # case-dir
    local ok=0 f
    for f in $REFFIELDS; do python3 "$FIELDS" "$1/$NEGEND" "$ref/neg/$NEGEND" 1e-10 "$f" || ok=1; done
    return $ok
}
echo "== negC: a negative Lee coefficient (OpenFOAM v2606), 3 steps, against stored v2606 results"
c="$WORK/negC"
negc "$c" "$VELA"
run "$c"
comparen "$c" || { echo "FAILED"; fail=1; }
ctl="$WORK/negC_control"
negc "$ctl" "$VELA"
for f in "$ctl"/*/*; do [ -f "$f" ] && sed -i 's/Version:  v2606/Version:  v2412/' "$f"; done
run "$ctl"
if comparen "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control (negC, banner v2412) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (negC, banner v2412): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 pool evaporation restart validation: PASS"
else
    echo "== v2412 pool evaporation restart validation: FAIL"
    exit 1
fi
