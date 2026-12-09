#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the trans-sonic pressure-based solver: VelaCFD (the
# `vela` command, as sonicFoam) against a real OpenFOAM installation, on the
# sonicFoam tutorials:
#   - shockTube (laminar, setFields initial state) to its full end time
#     (700 steps), with the tutorial's schemes;
#   - forwardStep (laminar Mach 3 flow over a step) to t = 0.05 (25 steps);
#   - prism (RAS kEpsilon with wall functions, supersonicFreestream far
#     field, waveTransmissive outlet) to t = 1e-4 (200 steps);
#   - movingCone (sonicDyMFoam: an axisymmetric wedge with a cone pushed by
#     velocityComponentLaplacian mesh motion, correctPhi on) to t = 5e-7
#     (50 fixed steps of 1e-8). Its uniform start would let round-off decide
#     the vanLeer limiters on the deforming cells, so U, e, K and
#     div(phid,p) use linearUpwind there.
# Every linear solver is replaced by a tight PBiCGStab solve (1e-16), so
# that the comparison checks the discretisation, not the smoother (VelaCFD's
# Gauss-Seidel is multicoloured).
#
# Two settings of the tutorials are changed so that round-off differences
# from the linear solvers cannot switch a discrete decision:
#   - forwardStep starts from a uniform field, where the limitedLinear limiter
#     of e, K and the pressure work term (div(phiv,p)) depends on the sign of
#     round-off-sized differences; those terms use linearUpwind (div(phid,p)
#     keeps limitedLinear). The flow becomes chaotic after about t = 0.07
#     (round-off grows 30-fold per 0.01), hence t = 0.05.
#   - prism's far-field walls are parallel to the flow, so their boundary
#     flux is round-off with a random sign and the inletOutlet conditions of
#     k and epsilon there flip between inflow and outflow; they are
#     zeroGradient here.
# VelaCFD runs with -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with Cp changed by 0.1% in
# the VelaCFD copy, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/sonic_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sonic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v sonicFoam >/dev/null || { echo "OpenFOAM is not sourced (sonicFoam not found)"; exit 1; }
for b in vela velaSonic; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/sonicFoam/laminar/forwardStep" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/sonicFoam"
echo "== OpenFOAM: $(command -v sonicFoam), tutorials: $TUT, work dir: $WORK"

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
tight = "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }"
sym = "{ solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }"
s = (s[:i] + 'solvers\n{\n    "(p|U|e|k|epsilon).*" ' + tight +
     '\n    "(pcorr|cellMotionU.*).*" ' + sym +
     '\n    "rho.*" { solver diagonal; }\n}' + s[k + 1:])
open(p, "w").write(s)
PY
}
newCase() {  # src dst end-time
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    if [ -d "$2/0.orig" ]; then rm -rf "$2/0" && cp -r "$2/0.orig" "$2/0"; fi
    fd -entry functions -remove "$2/system/controlDict" 2>/dev/null || true
    fd -entry endTime -set "$3" "$2/system/controlDict"
    fd -entry writeControl -set runTime "$2/system/controlDict"
    fd -entry writeInterval -set "$3" "$2/system/controlDict"
    fd -entry writePrecision -set 12 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    tightSolvers "$2"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A prep=() app=()

newCase "$TUT/laminar/shockTube" "$WORK/shockTube" 0.007
prep[shockTube]=setFields
cases+=("shockTube 0.007 U p T phi")

c="$WORK/forwardStep"
newCase "$TUT/laminar/forwardStep" "$c" 0.05
for t in "phi,e e" "phi,K K" "phiv,p p"; do
    read -r term f <<<"$t"
    fd -entry "divSchemes/div($term)" -set "Gauss linearUpwind grad($f)" "$c/system/fvSchemes"
done
cases+=("forwardStep 0.05 U p T phi")

c="$WORK/prism"
newCase "$TUT/RAS/prism" "$c" 0.0001
for f in k epsilon; do
    for w in topWall bottomWall; do fd -entry "boundaryField/$w" -set "{ type zeroGradient; }" "$c/0/$f"; done
done
cases+=("prism 0.0001 U p T phi k epsilon nut alphat")

c="$WORK/movingCone"
newCase "$TUT/../sonicDyMFoam/movingCone" "$c" 5e-7
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 1e-8 "$c/system/controlDict"
fd -entry "divSchemes/div(phi,U)" -set "Gauss linearUpwindV grad(U)" "$c/system/fvSchemes"
for t in "phi,e e" "phi,K K" "phid,p p"; do
    read -r term f <<<"$t"
    fd -entry "divSchemes/div($term)" -set "Gauss linearUpwind grad($f)" "$c/system/fvSchemes"
done
app[movingCone]=sonicDyMFoam
cases+=("movingCone 5e-07 U p T phi rhoUf meshPhi cellMotionUx")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    if [ -n "${prep[$name]:-}" ]; then
        (cd "$c" && ${prep[$name]} > log.prep 2>&1) || { echo "$name: ${prep[$name]} failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    a=${app[$name]:-sonicFoam}
    (cd "$c" && $a > log.sonicFoam 2>&1) || { echo "$name: $a failed"; tail "$c/log.sonicFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name (vela as $a, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
    a=$(grep -cE "^Time =" "$v/log.vela" || true)
    b=$(grep -cE "^Time =" "$c/log.sonicFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: $a in both"
    else
        echo "  time steps: DIFFER ($a against $b)"; fail=1
    fi
    python3 "$HERE/perturb_mu.py" "${v}_control" 1.001 Cp
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-6 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all sonicFoam validation gates passed"
