#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the compressible-liquid solver: VelaCFD (the `vela`
# command, as sonicLiquidFoam) against a real OpenFOAM installation, on the
# decompressionTank tutorial (a tank of water at 100 bar opened through a
# nozzle) to its full end time (200 steps). Every linear solver is replaced
# by a tight Krylov solve (1e-16), so that the comparison checks the
# discretisation, not the smoother. VelaCFD runs with -strict, so every
# setting of the case must be honoured.
#
# Must-fail control: the comparison is repeated with psi changed by 0.1% in
# the VelaCFD copy, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/sonic_liquid_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sonic_liquid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v sonicLiquidFoam >/dev/null || { echo "OpenFOAM is not sourced (sonicLiquidFoam not found)"; exit 1; }
for b in vela velaSonicLiquid; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/sonicLiquidFoam/decompressionTank" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/sonicLiquidFoam/decompressionTank"
echo "== OpenFOAM: $(command -v sonicLiquidFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
t=0.0001
fields="U p rho phi"
c="$WORK/decompressionTank"
rm -rf "$c"
cp -r "$TUT" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]*
fd -entry writeControl -set runTime "$c/system/controlDict"
fd -entry writeInterval -set "$t" "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
python3 - "$c/system/fvSolution" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("solvers")
j = s.index("{", i)
depth = 0
for k in range(j, len(s)):
    if s[k] == "{":
        depth += 1
    elif s[k] == "}":
        depth -= 1
        if depth == 0:
            break
s = (s[:i] + 'solvers\n{\n'
     '    "(p|U).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }\n'
     '    "rho.*" { solver diagonal; }\n'
     '}' + s[k + 1:])
open(p, "w").write(s)
PY
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }

v="${c}_vela"
rm -rf "$v" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
(cd "$c" && sonicLiquidFoam > log.sonicLiquidFoam 2>&1) ||
    { echo "sonicLiquidFoam failed"; tail "$c/log.sonicLiquidFoam"; exit 1; }

fail=0
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (sonicLiquidFoam)" "$v/log.vela" || { echo "vela did not run sonicLiquidFoam"; fail=1; }
echo "== decompressionTank (vela as sonicLiquidFoam, t = $t)"
python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
a=$(grep -cE "^Time =" "$v/log.vela" || true)
b=$(grep -cE "^Time =" "$c/log.sonicLiquidFoam" || true)
if [ "$a" = "$b" ]; then
    echo "  time steps: $a in both"
else
    echo "  time steps: DIFFER ($a against $b)"; fail=1
fi
python3 - "${v}_control/constant/thermodynamicProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"^(\s*psi\s+)([-+0-9.eE]+)(\s*;)", s, re.M)
new = float(m.group(2)) * 1.001
print(f"  control: psi {m.group(2)} -> {new!r}")
open(p, "w").write(s[:m.start(2)] + repr(new) + s[m.end(2):])
PY
"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-6 $fields > "${v}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== sonicLiquidFoam validation gate passed"
