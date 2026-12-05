#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the two-phase VOF solver: VelaCFD (`vela`, interFoam
# cases) against a real OpenFOAM interFoam on the laminar damBreak tutorial
# and variants of it:
#   damBreak             tutorial settings (MULESCorr, 2 alpha correctors,
#                        PISO with 3 correctors), fixed time step
#   damBreakAdjustable   tutorial settings with maxCo/maxAlphaCo time-step
#                        control: the deltaT sequence must be identical
#   damBreakExplicit     explicit MULES with 3 alpha sub-cycles
#   damBreakPimple       momentum predictor, 2 outer correctors, 2 alpha
#                        sub-cycles, alphaApplyPrevCorr
#   damBreakClosed       closed tank (p_rgh needs a reference level)
#   damBreakCN, damBreakCNExplicit
#                        Crank-Nicolson ddt(alpha) (MULESCorr and explicit)
#   damBreakCNFull       Crank-Nicolson for every ddt term (default)
#   damBreakCNMomentum   Crank-Nicolson ddt(rho,U) and ddt(U), Euler alpha
#   damBreakPorosity     explicitPorositySource (DarcyForchheimer, rotated
#                        axes) on a cellZone: fvOptions(rho, U)
#   damBreakSources      vectorSemiImplicitSource on a cellZone and
#                        limitVelocity
#   damBreakLTS          local time stepping (localEuler): rDeltaT from
#                        maxCo/maxAlphaCo, smoothed, spread, swept and damped
#   damBreakRAS          RAS damBreak tutorial (kEpsilon with wall
#                        functions), fixed time step
#   damBreakKOmegaSST    the same with kOmegaSST
#   damBreakRASLTS       RAS damBreak with local time stepping
#   capillaryRise        capillaryRise tutorial: constantAlphaContactAngle
#                        walls (45 degrees, gradient limit), explicit MULES
#                        with 2 sub-cycles, maxCo/maxAlphaCo 0.2
#   capillaryRiseTimeVarying, capillaryRiseDynamic
#                        timeVaryingAlphaContactAngle and
#                        dynamicAlphaContactAngle walls
# Each case is generated from its tutorial (blockMesh + setFields), the
# linear-solver tolerances are tightened (1e-13, relTol 0) so that the
# comparison checks the discretisation and the algorithm rather than solver
# iteration paths, and alpha.water, U, p_rgh, p and phi are compared (maximum
# difference below 2e-7 of the largest reference value; the codes agree to
# about 4e-8).
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the water viscosity
# changed by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs damBreak twice with binary output and requires
# identical bytes; its control changes the water viscosity by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ] &&
        [ -d "$d/multiphase/interFoam/laminar/capillaryRise" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v interFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream) in
# interFoam; a one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }

fd() { foamDictionary "$@" >/dev/null; }
alphaKey='"alpha.water.*"'
tutorialCase() {  # tutorial dst endTime deltaT adjustTimeStep writeInterval
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/multiphase/interFoam/laminar/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0/alpha.water"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    sed -i '/#sinclude/d' "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry deltaT -set "$4" "$c/system/controlDict"
    fd -entry adjustTimeStep -set "$5" "$c/system/controlDict"
    if [ "$5" = yes ]; then
        fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
    else
        fd -entry writeControl -set runTime "$c/system/controlDict"
    fi
    fd -entry writeInterval -set "$6" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    for k in "$alphaKey" '"pcorr.*"' p_rgh p_rghFinal U '"(U|k|epsilon).*"'; do
        # Only entries the tutorial has (capillaryRise's explicit alpha
        # solution has no linear solver).
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
damBreak() { tutorialCase damBreak/damBreak "$@"; }

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=() extraFields=()

c="$WORK/damBreak"
damBreak "$c" 0.05 0.001 no 0.05
cases+=("damBreak 0.05")

c="$WORK/damBreakAdjustable"
damBreak "$c" 0.1 0.001 yes 0.05
cases+=("damBreakAdjustable 0.1")

c="$WORK/damBreakExplicit"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 3 "$c/system/fvSolution"
cases+=("damBreakExplicit 0.03")

c="$WORK/damBreakPimple"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 2 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/alphaApplyPrevCorr" -add yes "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("damBreakPimple 0.03")

# Crank-Nicolson off-centring of the alpha equation (ddt(alpha)
# CrankNicolson 0.9; the momentum equation stays Euler), semi-implicit and
# explicit MULES.
c="$WORK/damBreakCN"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/ddt(alpha)' -add 'CrankNicolson 0.9' "$c/system/fvSchemes"
cases+=("damBreakCN 0.05")
c="$WORK/damBreakCNExplicit"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry 'ddtSchemes/ddt(alpha)' -add 'CrankNicolson 0.5' "$c/system/fvSchemes"
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
cases+=("damBreakCNExplicit 0.03")
# Crank-Nicolson everywhere (default CrankNicolson 0.9): alpha, the
# momentum ddt(rho,U), the pressure flux correction ddt(U) and the
# end-of-step alpha flux. And Crank-Nicolson momentum alone.
c="$WORK/damBreakCNFull"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/default' -set 'CrankNicolson 0.9' "$c/system/fvSchemes"
cases+=("damBreakCNFull 0.05")
c="$WORK/damBreakCNMomentum"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/ddt(rho,U)' -add 'CrankNicolson 0.7' "$c/system/fvSchemes"
fd -entry 'ddtSchemes/ddt(U)' -add 'CrankNicolson 0.7' "$c/system/fvSchemes"
cases+=("damBreakCNMomentum 0.05")

# Closed tank: the atmosphere becomes a wall, so p_rgh has no fixed level.
c="$WORK/damBreakClosed"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/alpha.water"
fd -entry PIMPLE/pRefPoint -add '(0.51 0.51 0.0073)' "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -add 1e5 "$c/system/fvSolution"
cases+=("damBreakClosed 0.03")

# fvOptions(rho, U): a cellZone around the lower part of the water column
# and the interface.
foamHeader() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}
zone() {  # case-dir
    { foamHeader dictionary topoSetDict
      printf 'actions (\n'
      printf ' { name zoneSet; type cellSet; action new; source boxToCell; sourceInfo { box (0 0.03 -1) (0.25 0.2 1); } }\n'
      printf ' { name zone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set zoneSet; } }\n'
      printf ');\n'; } > "$1/system/topoSetDict"
    (cd "$1" && topoSet > log.topoSet 2>&1) || { echo "$1: topoSet failed"; exit 1; }
}
# Porosity (DarcyForchheimer: rho-weighted, with the mixture's rho*nu).
c="$WORK/damBreakPorosity"
damBreak "$c" 0.05 0.001 no 0.05
zone "$c"
{ foamHeader dictionary fvOptions
  printf '%s\n' 'porosity1 { type explicitPorositySource; explicitPorositySourceCoeffs {' \
    '  selectionMode cellZone; cellZone zone; type DarcyForchheimer;' \
    '  DarcyForchheimerCoeffs { d (2e5 5e5 1e5); f (20 50 10);' \
    '    coordinateSystem { type cartesian; origin (0 0 0); coordinateRotation { type axesRotation; e1 (1 1 0); e2 (-1 1 0); } } } } }'
} > "$c/constant/fvOptions"
cases+=("damBreakPorosity 0.05")
# Explicit and implicit momentum sources (unweighted) and a velocity limit.
c="$WORK/damBreakSources"
damBreak "$c" 0.05 0.001 no 0.05
zone "$c"
{ foamHeader dictionary fvOptions
  printf '%s\n' 'src1 { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;' \
    '  injectionRateSuSp { U ((2 0.5 0) -1.5); } }' \
    'limitU { type limitVelocity; selectionMode all; max 0.6; }'
} > "$c/system/fvOptions"
cases+=("damBreakSources 0.05")

# Local time stepping: 30 pseudo-time steps of the tutorial with localEuler.
# A cap of 0.01 s on the local step keeps the comparison out of the range
# where large steps amplify the pressure solution's round-off.
c="$WORK/damBreakLTS"
damBreak "$c" 30 1 no 30
fd -entry writeControl -set timeStep "$c/system/controlDict"
for k in adjustTimeStep maxCo maxAlphaCo; do fd -entry $k -remove "$c/system/controlDict"; done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxAlphaCo -add 0.2 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.01 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTDampingCoeff -add 0.5 "$c/system/fvSolution"
cases+=("damBreakLTS 30")

# Turbulence (the incompressible model on the mixture's nu and phi). With
# maxCo 1 the large steps amplify round-off; a fixed step keeps the
# comparison at ~1e-8.
c="$WORK/damBreakRAS"
tutorialCase ../RAS/damBreak/damBreak "$c" 0.1 0.002 no 0.1
cases+=("damBreakRAS 0.1")
extraFields[damBreakRAS]="k epsilon nut"

c="$WORK/damBreakKOmegaSST"
tutorialCase ../RAS/damBreak/damBreak "$c" 0.1 0.002 no 0.1
fd -entry RAS/RASModel -set kOmegaSST "$c/constant/turbulenceProperties"
sed 's/epsilonWallFunction/omegaWallFunction/; s/object *epsilon;/object omega;/; s/\[0 2 -3 /[0 0 -1 /' \
    "$c/0/epsilon" > "$c/0/omega"
rm "$c/0/epsilon"
fd -entry 'divSchemes/div(phi,omega)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -remove "$c/system/fvSchemes"
fd -entry wallDist -add '{ method meshWave; }' "$c/system/fvSchemes"
sed -i 's/"(U|k|epsilon)\.\*"/"(U|k|omega).*"/' "$c/system/fvSolution"
cases+=("damBreakKOmegaSST 0.1")
extraFields[damBreakKOmegaSST]="k omega nut"

# Local time stepping with kEpsilon: the turbulence equations take the
# same per-cell time step. The codes agree to ~1e-9 over the first steps;
# round-off then grows (to ~4e-7 after 30 steps), so the gate stops at 15.
c="$WORK/damBreakRASLTS"
tutorialCase ../RAS/damBreak/damBreak "$c" 15 1 no 15
fd -entry writeControl -set timeStep "$c/system/controlDict"
for k in adjustTimeStep maxCo maxAlphaCo; do fd -entry $k -remove "$c/system/controlDict"; done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxAlphaCo -add 0.2 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.005 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTDampingCoeff -add 0.5 "$c/system/fvSolution"
cases+=("damBreakRASLTS 15")
extraFields[damBreakRASLTS]="k epsilon nut"

# Contact angle: the tutorial as it is, for about 300 adjustable steps.
c="$WORK/capillaryRise"
tutorialCase capillaryRise "$c" 0.003 1e-5 yes 0.003
cases+=("capillaryRise 0.003")
# The same with the angle varying in time (45 to 60 degrees over the run)
# and with the velocity-dependent dynamic angle.
c="$WORK/capillaryRiseTimeVarying"
tutorialCase capillaryRise "$c" 0.003 1e-5 yes 0.003
fd -entry boundaryField/walls -set \
    '{ type timeVaryingAlphaContactAngle; t0 0.0005; thetaT0 45; te 0.0025; thetaTe 60; limit gradient; value uniform 0; }' \
    "$c/0/alpha.water"
cases+=("capillaryRiseTimeVarying 0.003")
# The dynamic angle is decided by round-off where alpha is uniform: there the
# phase-fraction gradient is ~1e-12, its direction is noise, and the angle
# changes by (thetaA - thetaR) tanh(u/uTheta) with the sign of that noise.
# The codes agree to round-off for 160 steps; after one differing bit the
# runs separate (to ~1e-4), so the gate stops at 0.0009 (~140 steps).
# The CPU build's parallel sums (the PCG dot products) round differently
# with each OpenMP thread count, and with 1, 2 or 3 threads one of those
# noise-decided angles comes out differently between 0.0001 and 0.0002
# (1e-6 to 1e-3 at 0.0009). With 4 threads the run follows OpenFOAM's to
# ~1e-12, so this case always runs with 4 threads, whatever the machine.
c="$WORK/capillaryRiseDynamic"
tutorialCase capillaryRise "$c" 0.0009 1e-5 yes 0.0009
fd -entry boundaryField/walls -set \
    '{ type dynamicAlphaContactAngle; theta0 45; uTheta 0.1; thetaA 70; thetaR 20; limit gradient; value uniform 0; }' \
    "$c/0/alpha.water"
cases+=("capillaryRiseDynamic 0.0009")

# --- run and compare -----------------------------------------------------------
fields="alpha.water U p_rgh p phi"
fail=0
vela() {  # case-dir log-file
    if [[ $1 == */capillaryRiseDynamic_vela* ]]; then
        OMP_NUM_THREADS=4 "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    else
        "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    fi
}
for entry in "${cases[@]}"; do
    read -r name t <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of interFoam > log.interFoam 2>&1) || { echo "$name: interFoam failed"; tail "$c/log.interFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (interFoam)" "$v/log.vela" || { echo "$name: vela did not run interFoam"; fail=1; }
    echo "== $name (t = $t)"
    tol=${tolerance[$name]:-2e-7}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields ${extraFields[$name]:-} || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.interFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water viscosity x 1.001.
    python3 "$HERE/perturb_phase.py" "${v}_control" water nu 1.001 > /dev/null
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu.water x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the water viscosity gives different bytes.
d="$WORK/damBreak_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/damBreak" "$d$k"
    rm -rf "$d$k"/0.* "$d$k"/[1-9]* "$d$k"/log.interFoam
    fd -entry endTime -set 0.02 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.02 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_phase.py" "${d}ulp" water nu ulp > /dev/null
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreak, 20 steps, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cat "${d}1/0.02"/{alpha.water,U,p_rgh,p,phi}) <(cat "${d}2/0.02"/{alpha.water,U,p_rgh,p,phi}); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cat "${d}1/0.02"/{alpha.water,U,p_rgh,p,phi}) <(cat "${d}ulp/0.02"/{alpha.water,U,p_rgh,p,phi}); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all interFoam validation gates passed"
