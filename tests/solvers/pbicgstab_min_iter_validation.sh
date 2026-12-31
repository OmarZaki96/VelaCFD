#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# PBiCGStab's half-step exit with minIter against OpenFOAM v1912. OpenFOAM.com
# (v1912, v2412) tests nIterations >= minIter before counting the iteration,
# so with minIter 1 the first iteration always takes the full step; the
# OpenFOAM Foundation counts first (++nIterations >= minIter) and may stop at
# the half step. The case is the simpleFoam pitzDaily tutorial, 5 iterations,
# with U, k and epsilon solved by PBiCGStab/DILU at tolerance 0.5, relTol 0
# and minIter 1 (so the half step of the first iteration is always converged)
# and p by PCG/DIC to 1e-12: U, p, k and epsilon at 1e-8 of their largest
# value.
#
# Must-fail control: the same case with minIter 0, where the half-step exit
# is taken (what the Foundation form did with minIter 1).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/pbicgstab_min_iter_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pbicgstab_min_iter_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

ref="$WORK/openfoam"
rm -rf "${ref:?}"
cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$ref"
chmod -R u+w "$ref"
python3 - "$ref" <<'PY'
import re, sys
c = sys.argv[1]
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def solution(s):
    s = re.sub(r"\bp\n    \{.*?\n    \}", "p\n    {\n        solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0;\n    }",
               s, count=1, flags=re.S)
    return re.sub(r'"\(U\|k\|epsilon\|omega\|f\|v2\)"\n    \{.*?\n    \}',
                  '"(U|k|epsilon|omega|f|v2)"\n    {\n        solver PBiCGStab; preconditioner DILU; tolerance 0.5; '
                  'relTol 0; minIter 1;\n    }', s, count=1, flags=re.S)
edit(c + "/system/fvSolution", solution)
def control(s):
    s = re.sub(r"(\bendTime\s+)[^;]+;", r"\g<1>5;", s)
    s = re.sub(r"(\bwriteInterval\s+)[^;]+;", r"\g<1>5;", s)
    s = re.sub(r"(\bwritePrecision\s+)[^;]+;", r"\g<1>15;", s)
    return re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
edit(c + "/system/controlDict", control)
PY
grep -q "minIter 1;" "$ref/system/fvSolution" || { echo "fvSolution: minIter not set"; exit 1; }
(cd "$ref" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
cp -r "$ref" "$WORK/vela"
cp -r "$ref" "$WORK/control"
sed -i 's/ minIter 1;//' "$WORK/control/system/fvSolution"
(cd "$ref" && simpleFoam > log.simpleFoam 2>&1) || { echo "OpenFOAM failed"; tail -20 "$ref/log.simpleFoam"; exit 1; }
[ -d "$ref/5" ] || { echo "OpenFOAM wrote no 5"; exit 1; }

fail=0
compare() { python3 "$COMPARE" "$1/5" "$ref/5" 1e-8 U p k epsilon; }
if (cd "$WORK/vela" && "$BUILD/vela" > log.vela 2>&1) && [ -d "$WORK/vela/5" ] && compare "$WORK/vela"; then
    echo "PASS pitzDaily, PBiCGStab minIter 1, against OpenFOAM"
else
    echo "FAIL pitzDaily, PBiCGStab minIter 1, against OpenFOAM"
    fail=1
fi
if (cd "$WORK/control" && "$BUILD/vela" > log.vela 2>&1) && [ -d "$WORK/control/5" ] &&
    compare "$WORK/control" > /dev/null 2>&1; then
    echo "FAIL must-fail control (minIter 0) matches OpenFOAM's minIter 1 run"
    fail=1
else
    echo "PASS must-fail control (minIter 0) differs"
fi

if [ $fail -ne 0 ]; then
    echo "== PBiCGStab minIter validation: FAILED"
    exit 1
fi
echo "== PBiCGStab minIter validation: PASS"
