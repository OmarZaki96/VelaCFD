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
#   - nacaAirfoil (RAS LaunderSharmaKE, star4ToFoam mesh) for 10 steps.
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
s = (s[:i] + 'solvers\n{\n    "(p|U|e|k|epsilon).*" ' + tight +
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

# nacaAirfoil (RAS LaunderSharmaKE with wall functions, Mach 0.9 around a
# NACA airfoil, the tutorial's STAR-CD mesh through star4ToFoam with the
# symmetry planes made empty) for 10 steps. The flow starts uniform, so
# round-off picks discrete switches that the two codes cannot share:
#   - the cellLimited grad(U) inside the limitedLinearV limiter of U is a
#     ratio of round-off of the empty-direction Uz at most faces (the
#     limiter flips between upwind and linear): grad(U) is Gauss linear;
#   - the scalar limitedLinear of e, K and the pressure work: linearUpwind,
#     as forwardStep;
#   - the far-field corner where the supersonicFreestream inlet meets the
#     inletOutlet outlet has faces with round-off flux, whose in/out
#     switches flip after about 15 steps: hence 10 steps.
# epsilon spans 1e4 to 1e12 m2/s3, so k and epsilon are solved to 1e-24:
# the normalised residual is dominated by the wall cells, and at 1e-16 the
# low-epsilon wake cells (and nut there) stay 1e-3 apart.
prepNaca() {
    star4ToFoam -scale 1 "$TUT/../../resources/geometry/nacaAirfoil/nacaAirfoil" &&
        sed -i -e 's/symmetry\([)]*;\)/empty\1/' constant/polyMesh/boundary &&
        rm -f constant/cellTable constant/polyMesh/cellTableId constant/polyMesh/interfaces \
            constant/polyMesh/origCellId
}
c="$WORK/nacaAirfoil"
newCase "$TUT/RAS/nacaAirfoil" "$c" 4e-07
fd -entry "gradSchemes/grad(U)" -set "Gauss linear" "$c/system/fvSchemes"
fd -entry 'solvers/"(k|epsilon).*"' -add "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-24; relTol 0; maxIter 500; }" \
    "$c/system/fvSolution"
for t in "phi,e e" "phi,K K" "phid,p p"; do
    read -r term f <<<"$t"
    fd -entry "divSchemes/div($term)" -set "Gauss linearUpwind grad($f)" "$c/system/fvSchemes"
done
prep[nacaAirfoil]=prepNaca
cases+=("nacaAirfoil 4e-07 U p T phi k epsilon nut alphat")

# sonicDyMFoam movingCone (the tutorial: a cone moving at 160 m/s into
# still air, velocityComponentLaplacian motion, movingWallVelocity, wedge,
# correctPhi, 2 outer and 2 pressure correctors, the time step adjusted to
# maxCo 0.2) to t = 2e-6 (about 170 steps), and without correctPhi. The air
# starts at rest and uniform, so the TVD schemes of the tutorial (vanLeer)
# would be picked by round-off: they are linearUpwind here. pcorr and the
# mesh-motion solve are tightened too.
dym() {  # name
    local c="$WORK/$1"
    newCase "$TUT/../sonicDyMFoam/movingCone" "$c" 2e-06
    fd -entry writeControl -set adjustable "$c/system/controlDict"  # writes at exactly 2e-6
    fd -entry 'solvers/"pcorr.*"' -add "{ solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
    fd -entry solvers/cellMotionUx -add "{ solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
    for t in "phid,p p" "phi,K K" "phi,e e" "phi,U U"; do
        read -r term f <<<"$t"
        fd -entry "divSchemes/div($term)" -set "Gauss linearUpwind grad($f)" "$c/system/fvSchemes"
    done
    app[$1]=sonicDyMFoam
}
dym movingCone
cases+=("movingCone 2e-06 U p T phi rhoUf meshPhi cellMotionUx")
dym movingConeNoCorrectPhi
fd -entry PIMPLE/correctPhi -set no "$WORK/movingConeNoCorrectPhi/system/fvSolution"
cases+=("movingConeNoCorrectPhi 2e-06 U p T phi rhoUf meshPhi cellMotionUx")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    if [ -e "$c/system/blockMeshDict" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    fi
    if [ -n "${prep[$name]:-}" ]; then
        (cd "$c" && ${prep[$name]} > log.prep 2>&1) || { echo "$name: ${prep[$name]} failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    a_=${app[$name]:-sonicFoam}
    (cd "$c" && $a_ > log.sonicFoam 2>&1) || { echo "$name: $a_ failed"; tail "$c/log.sonicFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a_)" "$v/log.vela" || { echo "$name: vela did not run $a_"; fail=1; }
    echo "== $name (vela as $a_, t = $t)"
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
