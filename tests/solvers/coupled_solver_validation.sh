#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The coupled vector solver (fvSolution `type coupled; solver PBiCCCG;` with
# vector tolerances) against OpenFOAM v1912's fvMatrix::solveCoupled, on the
# pisoFoam RAS cavityCoupledU tutorial (kEpsilon), 20 time steps:
#
#   cavityCoupledU     the tutorial (fixedValue walls)
#   cavityCoupledSlip  the side and bottom walls slip: their diagonal
#                      coefficients differ by component, and the coupled
#                      matrix has one diagonal for all components (the x
#                      component of the boundary's coefficients), so the
#                      result differs from a segregated solve
#
# All solves converge to 1e-14 (p with PCG, k and epsilon with PBiCGStab, U
# with the coupled PBiCCCG), so the fields agree to round-off whatever the
# iteration path. The fields of the last time must agree to 1e-9 of the
# largest reference value. Must-fail controls: nu changed by 0.1% for
# cavityCoupledU; U solved segregated (PBiCGStab, same tolerance) for
# cavityCoupledSlip.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/coupled_solver_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: coupled_solver_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pisoFoam >/dev/null || { echo "OpenFOAM is not sourced (pisoFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pisoFoam/RAS/cavityCoupledU" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pisoFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() { rm -rf "$2" && cp -r "$1" "$2" && chmod -R u+w "$2" && rm -rf "$2"/log.*; }

base="$WORK/cavityCoupledU"
newCase "$TUT/incompressible/pisoFoam/RAS/cavityCoupledU" "$base"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
fsol="$base/system/fvSolution"
for k in p pFinal; do
    fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"
done
fd -entry 'solvers/"(k|epsilon|R|nuTilda)"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"
fd -entry solvers/U/tolerance -set '(1e-14 1e-14 1e-14)' "$fsol"
fd -entry solvers/U/maxIter -add 5000 "$fsol"
fd -entry endTime -set 0.1 "$base/system/controlDict"
fd -entry writeInterval -set 20 "$base/system/controlDict"
fd -entry writePrecision -set 17 "$base/system/controlDict"

slip="$WORK/cavityCoupledSlip"
newCase "$base" "$slip"
fd -entry boundaryField/fixedWalls -set '{ type slip; }' "$slip/0/U"

t=0.1
fields="U p k epsilon nut"
fail=0
for name in cavityCoupledU cavityCoupledSlip; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="${c}_vela"
    k="${c}_control"
    rm -rf "$v" "$k"
    cp -r "$c" "$v"
    cp -r "$c" "$k"
    (cd "$c" && pisoFoam > log.pisoFoam 2>&1) || { echo "$name: pisoFoam failed"; tail "$c/log.pisoFoam"; exit 1; }
    grep -q "DILUPBiCCCG:  Solving for Ux" "$c/log.pisoFoam" || { echo "$name: OpenFOAM did not solve U coupled"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "DILUPBiCCCG:  Solving for Ux" "$v/log.vela" || { echo "$name: vela did not solve U coupled"; fail=1; }
    echo "== $name (t = $t)"
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-9 $fields || fail=1
    if [ "$name" = cavityCoupledU ]; then
        python3 - "$k/constant/transportProperties" <<'EOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
m = re.search(r"(\bnu\b[^;]*?)([-+0-9.eE]+)(\s*;)", t)
new = float(m.group(2)) * 1.001
open(p, "w").write(t[: m.start(2)] + repr(new) + t[m.end(2):])
print(f"  control: nu {m.group(2)} -> {new!r}")
EOF
    else
        fd -entry solvers/U -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' \
            "$k/system/fvSolution"
        echo "  control: U solved segregated"
    fi
    "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1 || { echo "$name: control run failed"; tail "$k/log.vela"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "$k/$t" "$c/$t" 1e-9 $fields > "$k/compare.txt"; then
        echo "  must-fail control: PASSED the comparison"
        cat "$k/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== coupled solver validation passed"
