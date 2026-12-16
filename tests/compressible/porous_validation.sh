#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the compressible porous-media solver: VelaCFD (the
# `vela` command, as rhoPorousSimpleFoam) against a real OpenFOAM
# installation, on the angledDuct tutorials (k-epsilon, DarcyForchheimer
# porosity zone, fixedTemperatureConstraint), 20 SIMPLE iterations each:
#   - explicit: pressure-explicit porosity (nUCorrectors 0), as the tutorial;
#   - implicit: pressure-implicit porosity (nUCorrectors 2), the tensorial
#     rAU and the tensor-diffusivity pressure Laplacian;
#   - solidExplicit, solidImplicit: the same two modes with the
#     solidification porosity model (drag rho D(T), D a table).
# Every linear solver is replaced by a tight Krylov solve (1e-16), so that
# the comparison checks the discretisation, not the smoother.
#
# The implicit case aligns the porosity coordinate system with the axes
# (e1 (1 0 0)): its resistance tensors are then diagonal. With the
# tutorial's rotated system, the Debian/Ubuntu OpenFOAM v1912 binaries give
# odd-numbered cells a wrong velocity component: `trTU & tmp(vectorField)`
# writes its result into the input it is still reading (restrict-qualified
# loops), so the y component uses the already overwritten x. The resistance
# is still anisotropic and the duct is at 45 degrees, so the off-diagonal
# part of the pressure Laplacian (Sf & gamma) is exercised.
# VelaCFD runs with -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with mu changed by 0.1% in
# the VelaCFD copy, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/porous_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: porous_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPorousSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPorousSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPorousSimpleFoam/angledDuct/common" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoPorousSimpleFoam/angledDuct"
echo "== OpenFOAM: $(command -v rhoPorousSimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# Replaces the solvers dictionary of fvSolution by tight Krylov solves.
tightSolvers() {
    python3 - "$1/system/fvSolution" <<'PY'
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
     '    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }\n'
     '    "(U|e|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }\n'
     '}' + s[k + 1:])
open(p, "w").write(s)
PY
}
newCase() {  # variant dst iterations
    rm -rf "$2"
    mkdir -p "$2"
    cp -r "$TUT/$1/system" "$2/system"
    cp -r "$TUT/common/0.orig" "$2/0"
    cp -r "$TUT/common/constant" "$2/constant"
    chmod -R u+w "$2"
    rm -f "$2/system/blockMeshDict.m4"
    m4 "$TUT/common/blockMeshDict.m4" > "$2/system/blockMeshDict"
    fd -entry functions -remove "$2/system/controlDict" 2>/dev/null || true
    fd -entry endTime -set "$3" "$2/system/controlDict"
    fd -entry writeControl -set timeStep "$2/system/controlDict"
    fd -entry writeInterval -set "$3" "$2/system/controlDict"
    fd -entry writePrecision -set 12 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    tightSolvers "$2"
}

# --- cases -------------------------------------------------------------------
cases=()
newCase explicit "$WORK/explicit" 20
cases+=("explicit 20 explicit")
newCase implicit "$WORK/implicit" 20
fd -entry porosity1/coordinateSystem/e1 -set "(1 0 0)" "$WORK/implicit/constant/porosityProperties"
cases+=("implicit 20 implicit")
# The solidification porosity model (isotropic drag rho D(T), D a table of
# the temperature) in both pressure modes; the zone is held at 350 K.
solid() {  # dir
    python3 - "$1/constant/porosityProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("porosity1")
s = s[:i] + """porosity1
{
    type            solidification;
    cellZone        porosity;
    solidificationCoeffs
    {
        D table ((293 2000) (400 0));
        coordinateSystem { origin (0 0 0); e1 (1 0 0); e2 (0 0 1); }
    }
}
"""
open(p, "w").write(s)
PY
}
newCase explicit "$WORK/solidExplicit" 20
solid "$WORK/solidExplicit"
cases+=("solidExplicit 20 explicit")
newCase implicit "$WORK/solidImplicit" 20
solid "$WORK/solidImplicit"
cases+=("solidImplicit 20 implicit")
FIELDS="U p T phi k epsilon nut alphat"

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t mode <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && rhoPorousSimpleFoam > log.rhoPorousSimpleFoam 2>&1) ||
        { echo "$name: rhoPorousSimpleFoam failed"; tail "$c/log.rhoPorousSimpleFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (rhoPorousSimpleFoam)" "$v/log.vela" || { echo "$name: vela did not run rhoPorousSimpleFoam"; fail=1; }
    grep -q "Using pressure $mode porosity" "$v/log.vela" || { echo "$name: vela did not use $mode porosity"; fail=1; }
    echo "== $name (vela as rhoPorousSimpleFoam, $t iterations)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $FIELDS || fail=1
    python3 "$HERE/perturb_mu.py" "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-6 $FIELDS > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all rhoPorousSimpleFoam validation gates passed"
