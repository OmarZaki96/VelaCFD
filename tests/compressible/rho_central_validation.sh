#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the density-based solver: VelaCFD (the `vela` command,
# as rhoCentralFoam) against a real OpenFOAM installation, on the
# rhoCentralFoam tutorials:
#   - shockTube (Kurganov, vanLeer reconstruction, setFields initial state)
#     to its full end time;
#   - forwardStep (Mach 3 over a step: slip and symmetryPlane patches,
#     supersonic inlet, inletOutlet outlet), Kurganov and Tadmor;
#   - forwardStep with a viscosity (mu 5e-3), which adds the implicit
#     viscous and conductive corrections of U and e;
#   - obliqueShock;
#   - wedge15Ma5 (Mach 5 over a 15-degree wedge, to 0.02 s);
#   - LadenburgJet60psi (axisymmetric wedge mesh, Sutherland viscosity,
#     waveTransmissive, totalPressure and totalTemperature conditions);
#   - biconic25-55Run35 (Mach 8 over a biconic, the tutorial's
#     datToFoam/collapseEdges wedge mesh, adjustTimeStep), to t = 2e-5;
#   - turbulent forwardStep variants (RAS kOmegaSST, kEpsilon,
#     SpalartAllmaras, LES kEqn) and one with fvOptions and MRFProperties
#     (which rhoCentralFoam applies only to the model equations / ignores).
# All runs use adjustTimeStep (maxCo 0.2), so the time steps are compared
# too. forwardStep is chaotic over long times (round-off differences grow
# from about t = 0.07), so it runs to t = 0.05. The viscous corrections are
# solved to 1e-12 so that the comparison checks the discretisation, not the
# smoother (VelaCFD's Gauss-Seidel is multicoloured). VelaCFD runs with
# -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with Cp (inviscid cases)
# or mu (viscous case) changed by 0.1% in the VelaCFD copy, and that
# comparison must FAIL. A determinism gate runs forwardStep twice with
# binary output and requires identical bytes; its control changes Cp by one
# unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/rho_central_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: rho_central_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoCentralFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoCentralFoam not found)"; exit 1; }
for b in vela velaRhoCentral; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoCentralFoam/forwardStep" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoCentralFoam"
echo "== OpenFOAM: $(command -v rhoCentralFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    if [ -d "$2/0.orig" ]; then rm -rf "$2/0" && cp -r "$2/0.orig" "$2/0"; fi
    fd -entry writePrecision -set 12 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A control=() tolerance=() prep=() app=()

c="$WORK/shockTube"
newCase "$TUT/shockTube" "$c"
prep[shockTube]=setFields
cases+=("shockTube 0.007 U p T rho")
control[shockTube]="1.001 Cp"

c="$WORK/forwardStep"
newCase "$TUT/forwardStep" "$c"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("forwardStep 0.05 U p T rho")
control[forwardStep]="1.001 Cp"

c="$WORK/forwardStepTadmor"
newCase "$WORK/forwardStep" "$c"
fd -entry fluxScheme -set Tadmor "$c/system/fvSchemes"
cases+=("forwardStepTadmor 0.05 U p T rho")
control[forwardStepTadmor]="1.001 Cp"

# Viscous forwardStep: the U and e corrections solved tightly.
c="$WORK/forwardStepViscous"
newCase "$WORK/forwardStep" "$c"
fd -entry mixture/transport/mu -set 5e-3 "$c/constant/thermophysicalProperties"
for k in U e; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
cases+=("forwardStepViscous 0.05 U p T rho")
control[forwardStepViscous]="1.001 mu"

# Rarefied-gas walls: the viscous forwardStep with the step a
# maxwellSlipU wall (thermal creep and curvature terms on) and a
# smoluchowskiJumpT temperature jump (Pr from the transport entry).
c="$WORK/forwardStepRarefied"
newCase "$WORK/forwardStepViscous" "$c"
fd -entry boundaryField/obstacle -set "{ type maxwellSlipU; accommodationCoeff 0.85; Uwall uniform (0 0 0); \
thermalCreep on; curvature on; value uniform (0 0 0); }" "$c/0/U"
fd -entry boundaryField/obstacle -set "{ type smoluchowskiJumpT; accommodationCoeff 0.85; Twall uniform 1.1; \
gamma 1.4; value uniform 1; }" "$c/0/T"
cases+=("forwardStepRarefied 0.05 U p T rho")
control[forwardStepRarefied]="1.001 mu"

# Local time stepping (ddt localEuler: rDeltaT from the central-scheme
# wave speeds, maxCo, maxDeltaT and rDeltaTSmoothingCoeff) with JANAF
# thermodynamics (constant low-temperature Cp, so that the sensible
# enthalpy's reference value at Tstd = 298.15 K stays small in this
# nondimensional case; high-temperature coefficients that add
# 0.1 (T - Tcommon)^2 to Cp/R, continuous in Cp and h at Tcommon)
# and Sutherland viscosity: the viscous forwardStep, 60 pseudo-time steps
# (round-off differences grow quickly after that: 1e-11 at step 20, 1e-10
# at 60, 1e-5 at 200).
c="$WORK/forwardStepLTS"
newCase "$WORK/forwardStepViscous" "$c"
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 60 "$c/system/controlDict"
fd -entry writeInterval -set 60 "$c/system/controlDict"
fd -entry maxCo -set 0.5 "$c/system/controlDict"
fd -entry rDeltaTSmoothingCoeff -set 0.1 "$c/system/controlDict"
fd -entry thermoType/thermo -set janaf "$c/constant/thermophysicalProperties"
# (OpenFOAM's psiThermo has janaf only with sutherland transport.)
fd -entry thermoType/transport -set sutherland "$c/constant/thermophysicalProperties"
fd -entry mixture/transport -set "{ As 0.01; Ts 1; }" "$c/constant/thermophysicalProperties"
fd -entry mixture/thermodynamics -set "{ Tlow 0.5; Thigh 5; Tcommon 1.5; \
highCpCoeffs (3.625 -0.3 0.1 0 0 -1.0125 3); lowCpCoeffs (3.4 0 0 0 0 -0.9 3); }" \
    "$c/constant/thermophysicalProperties"
cases+=("forwardStepLTS 60 U p T rho rDeltaT")
control[forwardStepLTS]="1.001 As"

c="$WORK/obliqueShock"
newCase "$TUT/obliqueShock" "$c"
fd -entry endTime -set 0.5 "$c/system/controlDict"
fd -entry writeInterval -set 0.5 "$c/system/controlDict"
cases+=("obliqueShock 0.5 U p T rho")
control[obliqueShock]="1.001 Cp"

# wedge15Ma5: Mach 5 flow over a 15-degree wedge (2-D, empty sides,
# oblique shock off the ramp), the tutorial's fixed time step to 0.02 s.
c="$WORK/wedge15Ma5"
newCase "$TUT/wedge15Ma5" "$c"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
cases+=("wedge15Ma5 0.02 U p T rho")
control[wedge15Ma5]="1.001 Cp"

# LadenburgJet60psi: an axisymmetric (wedge) under-expanded jet started
# from the tutorial's converged 0 directory (not 0.orig), with Sutherland
# viscosity, waveTransmissive pressure at the outlet and totalPressure /
# totalTemperature at the freestream boundary, to the tutorial's end time
# (about 7600 steps). The tutorial's transport Pr is removed: OpenFOAM's
# sutherland transport does not read it, which -strict reports.
c="$WORK/LadenburgJet60psi"
rm -rf "$c"
cp -r "$TUT/LadenburgJet60psi" "$c"
chmod -R u+w "$c"
rm -rf "$c/0.orig" "$c"/[1-9]* "$c"/log.* "$c/constant/polyMesh"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry mixture/transport/Pr -remove "$c/constant/thermophysicalProperties"
for k in U e; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
cases+=("LadenburgJet60psi 2e-05 U p T rho")
control[LadenburgJet60psi]="1.001 Cp"
# The same with local time stepping (the waveTransmissive outlet then takes
# its time step from rDeltaT of its cells), 200 pseudo-time steps.
c="$WORK/LadenburgJetLTS"
rm -rf "$c" && cp -r "$WORK/LadenburgJet60psi" "$c"
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 200 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 200 "$c/system/controlDict"
fd -entry rDeltaTSmoothingCoeff -set 0.1 "$c/system/controlDict"
cases+=("LadenburgJetLTS 200 U p T rho rDeltaT")
control[LadenburgJetLTS]="1.001 Cp"

# Turbulent forwardStep: mu 5e-4, the step a no-slip wall with wall
# functions (compressible::alphatWallFunction), k and omega/epsilon/nuTilda
# from a uniform inlet value, to t = 0.05. muEff = mu + rho*nut in the
# momentum and stress work terms, alphaEff = CpByCpv*(alpha + alphat) in the
# energy correction, turbulence->correct() with the mass flux at the end of
# each step. Models: kOmegaSST, kEpsilon, SpalartAllmaras with
# nutUSpaldingWallFunction, and LES kEqn.
turbField() {  # case name dimensions value wall-entry
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\ndimensions %s;\ninternalField uniform %s;\nboundaryField { inlet { type fixedValue; value uniform %s; } outlet { type inletOutlet; inletValue uniform %s; value uniform %s; } bottom { type symmetryPlane; } top { type symmetryPlane; } defaultFaces { type empty; } obstacle { %s } }\n' \
        "$2" "$3" "$4" "$4" "$4" "$4" "$5" > "$1/0/$2"
}
calcField() {  # case name dimensions wall-type
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\ndimensions %s;\ninternalField uniform 0;\nboundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; } bottom { type symmetryPlane; } top { type symmetryPlane; } defaultFaces { type empty; } obstacle { type %s; value uniform 0; } }\n' \
        "$2" "$3" "$4" > "$1/0/$2"
}
turbulentCase() {  # name simulationType model nut-wall-function field...
    local c="$WORK/$1" f
    newCase "$WORK/forwardStep" "$c"
    python3 - "$c/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"(obstacle\s*\{\s*type\s+)patch", r"\1wall", s)
open(p, "w").write(s)
PY
    fd -entry mixture/transport/mu -set 5e-4 "$c/constant/thermophysicalProperties"
    fd -entry boundaryField/obstacle -set '{ type noSlip; }' "$c/0/U"
    for k in U e; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
            "$c/system/fvSolution"
    done
    fd -entry 'solvers/"(k|omega|epsilon|nuTilda)"' \
        -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    calcField "$c" nut "[0 2 -1 0 0 0 0]" "$4"
    calcField "$c" alphat "[1 -1 -1 0 0 0 0]" compressible::alphatWallFunction
    for f in "${@:5}"; do
        case $f in
            k) turbField "$c" k "[0 2 -2 0 0 0 0]" 0.01 "type kqRWallFunction; value uniform 0.01;" ;;
            omega) turbField "$c" omega "[0 0 -1 0 0 0 0]" 10 "type omegaWallFunction; value uniform 10;" ;;
            epsilon) turbField "$c" epsilon "[0 2 -3 0 0 0 0]" 0.001 "type epsilonWallFunction; value uniform 0.001;" ;;
            nuTilda) turbField "$c" nuTilda "[0 2 -1 0 0 0 0]" 0.003 "type fixedValue; value uniform 0;" ;;
        esac
        fd -entry "divSchemes/div(phi,$f)" -add "Gauss upwind" "$c/system/fvSchemes"
    done
    if [ "$2" = RAS ]; then
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType RAS;\nRAS { RASModel %s; turbulence on; printCoeffs on; }\n' \
            "$3" > "$c/constant/turbulenceProperties"
    else
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType LES;\nLES { LESModel %s; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }\n' \
            "$3" > "$c/constant/turbulenceProperties"
    fi
    fd -entry wallDist -add "{ method meshWave; }" "$c/system/fvSchemes"
    cases+=("$1 0.05 U p T rho ${*:5} nut alphat")
    control[$1]="1.001 mu"
}
turbulentCase forwardStepKOmegaSST RAS kOmegaSST nutkWallFunction k omega
turbulentCase forwardStepKEpsilon RAS kEpsilon nutkWallFunction k epsilon
turbulentCase forwardStepSpalartAllmaras RAS SpalartAllmaras nutUSpaldingWallFunction nuTilda
turbulentCase forwardStepKEqn LES kEqn nutkWallFunction k
# fvOptions act on the model equations only (a k source), not on U or e,
# and MRFProperties is never read, as in OpenFOAM v1912's rhoCentralFoam.
turbulentCase forwardStepFvOptions RAS kOmegaSST nutkWallFunction k omega
c="$WORK/forwardStepFvOptions"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }\nsrcU { type vectorSemiImplicitSource; selectionMode all; volumeMode absolute; injectionRateSuSp { U ((1 0 0) 0); } }\nsrcK { type scalarSemiImplicitSource; selectionMode all; volumeMode specific; injectionRateSuSp { k (0.5 0); e (1 0); } }\n' \
    > "$c/constant/fvOptions"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }\nMRF1 { cellZone all; active yes; nonRotatingPatches (); origin (0 0 0); axis (0 0 1); omega 10; }\n' \
    > "$c/constant/MRFProperties"

# biconic25-55Run35: Mach 8 viscous flow over a 25/55 degree biconic
# (axisymmetric wedge) on the tutorial's own mesh (blockMesh, datToFoam of
# grid256.dat, collapseEdges, wedge patches), Sutherland viscosity and
# adjustTimeStep at maxCo 0.5, to t = 2e-5. The viscous corrections are
# solved tightly.
prepBiconic() {
    datToFoam grid256.dat &&
        cat constant/pointsHeader constant/points.tmp > constant/polyMesh/points &&
        collapseEdges -overwrite &&
        sed -f constant/wedgeScr constant/polyMesh/boundary > boundary.tmp &&
        mv boundary.tmp constant/polyMesh/boundary
}
c="$WORK/biconic25-55Run35"
newCase "$TUT/biconic25-55Run35" "$c"
fd -entry endTime -set 2e-5 "$c/system/controlDict"
fd -entry writeInterval -set 2e-5 "$c/system/controlDict"
for k in U e; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
prep[biconic25-55Run35]=prepBiconic
cases+=("biconic25-55Run35 2e-05 U p T rho")
control[biconic25-55Run35]="1.001 As"

# rhoCentralDyMFoam movingCone (the tutorial: a cone moving at 160 m/s
# into still air, velocityComponentLaplacian mesh motion, movingWallVelocity
# on the cone, viscous, wedge) to t = 2e-6 (about 900 steps at maxCo 0.2):
# the fluxes relative to the mesh motion, the absolute pressure work, the
# old cell volumes in the explicit updates, the time step from the previous
# step's Courant number. Its unused p solver entries are removed (-strict);
# the U, e and motion solves are tightened (Vela's Gauss-Seidel is
# multicoloured), which keeps every time step bit-identical.
c="$WORK/movingCone"
newCase "$TUT/../rhoCentralDyMFoam/movingCone" "$c"
fd -entry endTime -set 2e-6 "$c/system/controlDict"
fd -entry writeInterval -set 2e-6 "$c/system/controlDict"
for k in p pFinal; do fd -entry "solvers/$k" -remove "$c/system/fvSolution"; done
for k in '"(U|h|e|R|k|epsilon|omega)"' '"(U|h|e|R|k|epsilon|omega)Final"'; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
fd -entry solvers/cellMotionUx/tolerance -set 1e-15 "$c/system/fvSolution"
fd -entry solvers/cellMotionUx/maxIter -add 5000 "$c/system/fvSolution"
cases+=("movingCone 2e-06 U p T rho meshPhi cellMotionUx")
app[movingCone]=rhoCentralDyMFoam
control[movingCone]="1.001 Cp"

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
    a_=${app[$name]:-rhoCentralFoam}
    (cd "$c" && $a_ > log.rhoCentralFoam 2>&1) || { echo "$name: $a_ failed"; tail "$c/log.rhoCentralFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a_)" "$v/log.vela" || { echo "$name: vela did not run $a_"; fail=1; }
    echo "== $name (vela as $a_, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.rhoCentralFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # shellcheck disable=SC2086
    python3 "$HERE/perturb_mu.py" "${v}_control" ${control[$name]}
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# OpenFOAM v2412 merged rhoCentralDyMFoam into rhoCentralFoam: the same
# movingCone with a v2412 banner and `application rhoCentralFoam` must run
# as rhoCentralDyMFoam and agree with v1912 rhoCentralDyMFoam (v2412 gives
# the same steps; the tutorial matches v2412 to 3e-11).
if [ -d "$WORK/movingCone_vela" ] && { [ -z "${VELA_CASES:-}" ] || [[ movingCone =~ $VELA_CASES ]]; }; then
    v="$WORK/movingCone_v2412"
    rm -rf "$v" && cp -r "$WORK/movingCone" "$v"
    rm -rf "$v"/[1-9]* "$v"/0.[0-9]* "$v"/log.*
    fd -entry application -set rhoCentralFoam "$v/system/controlDict"
    # (foamDictionary writes its own banner: set the version line after it.)
    sed -i 's/^|  \\\\    \/   O peration     | Version:.*/|  \\\\    \/   O peration     | Version:  v2412                                 |/' \
        "$v/system/controlDict"
    grep -q "Version:  v2412" "$v/system/controlDict" || { echo "  could not set the v2412 banner"; fail=1; }
    echo "== movingCone with a v2412 header (application rhoCentralFoam)"
    if vela "$v" "$v/log.vela"; then
        grep -q "^VelaCFD .* vela (rhoCentralDyMFoam)" "$v/log.vela" ||
            { echo "  v2412 rhoCentralFoam did not run as rhoCentralDyMFoam"; fail=1; }
        python3 "$COMPARE" "$v/2e-06" "$WORK/movingCone/2e-06" "${tolerance[movingCone]:-1e-6}" \
            U p T rho meshPhi cellMotionUx || fail=1
    else
        echo "  vela failed"; tail "$v/log.vela"; fail=1
    fi
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in Cp gives different bytes.
d="$WORK/forwardStep_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/forwardStep_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_mu.py" "${d}ulp" ulp Cp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (forwardStep, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.05" "${d}2/0.05" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.05" "${d}ulp/0.05" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all rhoCentralFoam validation gates passed"
