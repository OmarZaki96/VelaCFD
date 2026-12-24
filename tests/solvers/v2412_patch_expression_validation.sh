#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's patch expression PatchFunction1
# (`uniformValue { type expression; ... }` of uniformFixedValue,
# PatchFunction1Types::PatchExprField), in the form of v2412's
# compressible/rhoSimpleFoam/squareBendLiq tutorial: `variables` and an
# `expression` (#{ ... #}) using the run's fields on the patch, the cells
# next to it (internalField), the patch snGrad, deltaT(), time() and arg(),
# with a `functions<scalar>` entry that the expression does not call.
# The case is the heated box of tests/heatTransfer's v2412WallHeatFlux gate
# (rhoSimpleFoam, kOmegaSST) with its roof temperature given by such an
# expression, 20 iterations. The Ubuntu OpenFOAM v1912 that CI installs has
# no patch expression PatchFunction1, so the fields are compared with what
# OpenFOAM v2412 computed for the same case, stored gzipped in
# data/v2412PatchExpression (17 digits).
# Must-fail controls: the expression's snGrad coefficient 1% higher and its
# arg() coefficient doubled must FAIL against the reference, and an
# expression that calls its functions<scalar> entry must be refused.
#
# MAKE_REFERENCE=1 with OF2412RUN="<runner>" (runs `<runner> <case dir>
# <cmd>` in an OpenFOAM v2412 environment) rewrites the reference.
#
# Usage: tests/solvers/v2412_patch_expression_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_patch_expression_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_patch_expression_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
CASE="$HERE/../heatTransfer/data/v2412WallHeatFlux/case"
REF="$HERE/data/v2412PatchExpression"
FIELDS="$HERE/compare_fields.py"
END=20
REFFIELDS="T U p"
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

makeCase() {  # <dir> [snGrad coefficient] [arg coefficient] [call the function]
    local c=$1
    rm -rf "${c:?}"
    cp -r "$CASE" "$c"
    python3 - "$c/0.orig/T" "${2:-0.05}" "${3:-0.001}" "${4:-}" <<'PY'
import re, sys
path, kgrad, karg, call = sys.argv[1:5]
s = open(path).read()
i = s.index("    roof\n")
j = s.index("    }\n", i) + len("    }\n")
use = " + 0*fn:trigger(arg())" if call else ""
roof = """    roof
    {
        type            uniformFixedValue;
        uniformValue
        {
            type        expression;
            functions<scalar>
            {
                trigger
                {
                    type     functionObjectTrigger;
                    triggers (2 4);
                    defaultValue true;
                }
            }
            variables
            (
                "Tref = 285"
                "par1 = mag(internalField(U))/(mag(snGrad(T)) + 1)"
            );
            expression
            #{
                Tref + 0.5*(internalField(T) - Tref) + %s*snGrad(T)
              + par1*deltaT()/time() + %s*arg()%s
            #};
        }
        value           uniform 293;
    }
""" % (kgrad, karg, use)
s = s[:i] + roof + s[j:]
open(path, "w").write(s)
PY
    if [ -n "$MAKE_REFERENCE" ]; then
        chmod -R a+rwX "$c"
        $OF2412RUN "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
    cp -r "$c/0.orig" "$c/0"
}

if [ -n "$MAKE_REFERENCE" ]; then
    c="$WORK/reference"
    makeCase "$c"
    $OF2412RUN "$c" rhoSimpleFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; tail -20 "$c/log.run"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $REFFIELDS; do gzip -9 -n -c "$c/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $REFFIELDS; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

compare() {  # <case dir>
    local ok=0
    python3 "$FIELDS" "$1/$END" "$ref" 1e-9 T@293 U || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-7 p@101325 || ok=1
    return $ok
}

runVela() {  # <case dir>
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
echo "== heated box, roof temperature a v2412 patch expression (rhoSimpleFoam), $END iterations, against stored OpenFOAM v2412 results"
c="$WORK/run"
makeCase "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

control() {  # <label> <makeCase arguments after the dir...>
    local label=$1 c="$WORK/control"
    shift
    makeCase "$c" "$@"
    runVela "$c"
    if compare "$c" > /dev/null; then
        echo "  $label: the fields match the reference  FAILED"
        fail=1
    else
        echo "  $label: the fields differ from the reference, as they should"
    fi
}
control "snGrad coefficient 1% higher" 0.0505
control "arg() coefficient doubled" 0.05 0.002

c="$WORK/calls"
makeCase "$c" 0.05 0.001 call
if (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "  an expression calling its functions<scalar> entry: ran  FAILED"
    fail=1
elif grep -q "expression calling its functions<scalar> entry trigger" "$c/log.vela"; then
    echo "  an expression calling its functions<scalar> entry: refused by name, as it should"
else
    echo "  an expression calling its functions<scalar> entry: wrong failure  FAILED"
    tail -5 "$c/log.vela"
    fail=1
fi

[ $fail -eq 0 ] && echo "v2412 patch expression PatchFunction1: matches OpenFOAM v2412" ||
    { echo "v2412 patch expression PatchFunction1: FAILED"; exit 1; }
