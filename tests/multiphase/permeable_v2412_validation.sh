#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's phase-permeable wall conditions in
# interFoam (the damBreakPermeable tutorial's):
#   p_rgh prghPermeableAlphaTotalPressure: a mixed condition that the
#     pressure equation sets (constrainPressure's updateSnGrad): the total
#     pressure p0 - 0.5 rho neg(phi) |U|^2 - rho (g.Cf - ghRef) where the
#     water fraction is below alphaMin, the fixed-flux gradient elsewhere;
#   U permeableAlphaPressureInletOutletVelocity: the flux-normal velocity
#     on inflow, zero gradient on outflow, a wall (zero) where the water
#     fraction reaches alphaMin; assignment keeps the normal part there.
# It also checks v2412's near-wall distance for wall functions, which takes
# the wall faces of all wall patches together (a cell in the corner between
# two wall patches sees both).
#
# Case: the damBreak RAS tutorial as CI installs it (v1912) with the v2412
# banner, `density variable` (as damBreakPermeable), the two conditions on
# rightWall (alphaMin 0.01), a second water block against rightWall so that
# both branches of the conditions are used, and converged linear solvers;
# 10 steps of 1e-3 s. Compared with what OpenFOAM v2412 computed for the
# same case, stored in tests/multiphase/data/permeableV2412 (17 digits).
# The case is also run decomposed (vela decomposePar, simple 2 2 1, which
# writes p in its v2412 PatchFunction1 form "constant 0") against the same
# reference. Must-fail control: alphaMin 2 (rightWall open to the water too)
# must differ.
#
# MAKE_REFERENCE=1 (with INTERFOAM set to a command that runs OpenFOAM
# v2412's interFoam in the current directory, default interFoam) rewrites
# the stored reference. FOAM_TUTORIALS must point at the v1912 tutorials.
#
# Usage: tests/multiphase/permeable_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "permeable_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: permeable_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/permeableV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
T_END=0.01
COMPARED="U p_rgh alpha.water k epsilon nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/damBreak/damBreak" ] &&
        { TUT="$d/multiphase/interFoam/RAS/damBreak/damBreak"; break; }
done
[ -n "$TUT" ] || { echo "SKIP: no damBreak RAS tutorial (set FOAM_TUTORIALS)"; exit 0; }

# makeCase dir alphaMin
makeCase() {
    local c=$1 alphaMin=$2
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    rm -f "$c/0/alpha.water.orig"
    cp "$TUT/0/alpha.water.orig" "$c/0/alpha.water"
    python3 - "$c" "$alphaMin" "$T_END" <<'PY'
import re, sys
c, alphaMin, tEnd = sys.argv[1:4]
banner = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "| Version:  v2412                                                            |\n"
          "\\*---------------------------------------------------------------------------*/\n")
p = c + "/system/controlDict"
s = open(p).read()
s = s[s.index("FoamFile"):]
for k, v in (("endTime", tEnd), ("deltaT", "0.001"), ("writeControl", "timeStep"), ("writeInterval", "10"),
             ("writePrecision", "17"), ("adjustTimeStep", "no")):
    s = re.sub(r"(?m)^%s\s+[^;]*;" % k, "%s %s;" % (k, v), s)
open(p, "w").write(banner + s)
p = c + "/system/fvSolution"
s = open(p).read()
s = re.sub(r"tolerance\s+[0-9.eE+-]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[0-9.eE+-]+;", "relTol 0;", s)
s = re.sub(r'"\(U\|k\|epsilon\)\.\*"\s*\{[^}]*\}', '"(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; '
           'tolerance 1e-14; relTol 0; maxIter 5000; }', s)
open(p, "w").write(s)
p = c + "/system/fvSchemes"
s = open(p).read()
s = s.replace("div(phi,k)", "div(rhoPhi,k)").replace("div(phi,epsilon)", "div(rhoPhi,epsilon)")
open(p, "w").write(s)
p = c + "/constant/turbulenceProperties"
s = open(p).read()
s = re.sub(r"(?m)^simulationType\s+RAS;", "simulationType RAS;\ndensity variable;", s)
open(p, "w").write(s)


def setPatch(path, patch, body):
    s = open(path).read()
    i = s.index("boundaryField")
    j = s.index(patch, i)
    a = s.index("{", j)
    b = s.index("}", a)
    open(path, "w").write(s[:a] + "{\n        " + body + "\n    " + s[b:])


setPatch(c + "/0/U", "rightWall", "type permeableAlphaPressureInletOutletVelocity; alpha alpha.water; "
         "alphaMin %s; value uniform (0 0 0);" % alphaMin)
setPatch(c + "/0/p_rgh", "rightWall", "type prghPermeableAlphaTotalPressure; alpha alpha.water; "
         "alphaMin %s; p uniform 0; value uniform 0;" % alphaMin)
p = c + "/system/setFieldsDict"
s = open(p).read()
k = s.index("regions")
k = s.index("(", k) + 1
s = s[:k] + ("\n    boxToCell\n    {\n        box (0.5 0 -1) (1 0.1 1);\n        fieldValues\n        (\n"
             "            volScalarFieldValue alpha.water 1\n        );\n    }\n") + s[k:]
open(p, "w").write(s)
PY
    grep -q "permeableAlphaPressureInletOutletVelocity" "$c/0/U" || { echo "$c: U condition not set"; exit 1; }
    grep -q "prghPermeableAlphaTotalPressure" "$c/0/p_rgh" || { echo "$c: p_rgh condition not set"; exit 1; }
    grep -q '"(U|k|epsilon)\.\*" { solver PBiCGStab' "$c/system/fvSolution" ||
        { echo "$c: U/k/epsilon solver not replaced"; exit 1; }
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    makeCase "$WORK/ref" 0.01
    (cd "$WORK/ref" && ${INTERFOAM:-interFoam} > log.interFoam 2>&1) || { tail -20 "$WORK/ref/log.interFoam"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $COMPARED; do cp "$WORK/ref/$T_END/$f" "$REF/"; done
    echo "reference written to $REF"
    exit 0
fi

fail=0
runVela() {
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^OpenFOAM v2412 forms (controlDict header)" "$1/log.vela" ||
        { echo "$1: the log does not name the v2412 forms"; return 1; }
}

echo "== permeable rightWall: Vela against the stored OpenFOAM v2412 results"
makeCase "$WORK/permeable" 0.01
if runVela "$WORK/permeable"; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/permeable/$T_END" "$REF" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
else
    fail=1
fi

# (p is a PatchFunction1: v2412's processor files write it "constant 0".)
echo "== the same with p given as a Function1 (constant 0)"
makeCase "$WORK/function1" 0.01
sed -i 's/p uniform 0; value uniform 0;/p constant 0; value uniform 0;/' "$WORK/function1/0/p_rgh"
grep -q "p constant 0;" "$WORK/function1/0/p_rgh" || { echo "  p not replaced  FAILED"; fail=1; }
if runVela "$WORK/function1"; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/function1/$T_END" "$REF" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
else
    fail=1
fi
echo "== the same case decomposed (4 processors, vela decomposePar writes p as its PatchFunction1 \"constant 0\")"
c="$WORK/permeablePar"
makeCase "$c" 0.01
printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n' \
    > "$c/system/decomposeParDict"
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
if (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) &&
    grep -q "^ *p *constant 0;" "$c/processor0/0/p_rgh" &&
    (cd "$c" && $MPIRUN -np 4 "$BUILD/vela" -strict -parallel > log.vela 2>&1) &&
    (cd "$c" && "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1); then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$T_END" "$REF" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
else
    echo "  decomposed run failed"; for l in "$c"/log.*; do tail -n 5 "$l"; done; fail=1
fi

echo "== must-fail control: alphaMin 2 (open to the water)"
makeCase "$WORK/open" 2
if runVela "$WORK/open"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/open/$T_END" "$REF" "$TOL" $COMPARED > "$WORK/open/compare.log" 2>&1; then
        cat "$WORK/open/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    fail=1
fi

[ $fail = 0 ] && echo "PASS: permeableV2412" || { echo "FAIL: permeableV2412"; exit 1; }
