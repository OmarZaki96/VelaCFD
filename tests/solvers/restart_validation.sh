#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Restart gate: restarting from a written time with the backward or the
# Crank-Nicolson ddt scheme.
# OpenFOAM v1912 writes the old time level of every field that keeps two
# (<field>_0: U_0, phi_0, p_0, rho_0, k_0, ...) and reads them back on a
# restart, so the first step after it is the same second-order step as in
# the uninterrupted run; without them the old-old level is a copy of the old
# one (still the backward weights, not Euler). For each case:
#
#   1. OpenFOAM runs from 0 to the restart time and on to the end time.
#   2. OpenFOAM restarts from its restart-time directory (the reference).
#   3. VelaCFD restarts from the same directory: must match the reference.
#   4. Must-fail control: VelaCFD restarts with the <field>_0 files removed
#      and must NOT match (so the gate sees whether they are read).
#   5. VelaCFD runs from 0 itself, then restarts from its own restart-time
#      directory; OpenFOAM restarting from that directory must match it (so
#      VelaCFD writes the files OpenFOAM needs). Where OpenFOAM's restart
#      reproduces its uninterrupted run exactly, VelaCFD's must reproduce
#      its own bit for bit.
#
# Cases: a laminar channel, the same channel with kEpsilon (pimpleFoam) and
# with a scalarTransport function object (s_0, PAT0),
# rhoPimpleFoam sineWaveDamping (also on two processors with a massFlowRate
# inlet), buoyantPimpleFoam and
# buoyantBoussinesqPimpleFoam hotRoom (backward everywhere). The *CN cases
# (KIND=cn) use CrankNicolson (0.9, floatingObject 0.5) everywhere: there the
# scheme's state is in the ddt0(...)/ddtCorrDdt0(...) fields, which step 4
# removes instead (channel, channelKEpsilon, sineWaveDamping, hotRoom buoyant
# and Boussinesq, interFoam damBreak, damBreak on a stretching mesh, the
# floatingObject tutorial, rhoPimpleFoam on the rotating AMI mixer, and the twoPhaseEulerFoam, reactingTwoPhaseEulerFoam,
# reactingMultiphaseEulerFoam and multiphaseEulerFoam bubble columns, and
# the reactingTwoPhaseEulerFoam evaporating column). Step 5
# also compares the two codes' uninterrupted runs. steadyFixedFlux: a
# steady simpleFoam restart with relaxed p and fixedFluxPressure walls (the
# written wall values are read back). sbrStressRestart: a moveDynamicMesh
# restart with displacementSBRStress (the written cellMotion values feed the
# first step's gradient). solidTransientRestart: solidDisplacementFoam with
# d2dt2 Euler restarted (D_0 is written and read back as the old-old level).
# restartPrecision checks
# the names of the time directories written after a restart.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/restart_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/laminar/sineWaveDamping" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
tight() { # case, solver dictionary keys...: converged linear solves
    local c=$1
    shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
fail=0

# Copies the case's constant, system, 0 and the restart time directory.
# vela_restart <dir> <log>: vela on a restart copy; PAR=1 runs it on two
# processors (vela decomposePar of the restart time, reconstructPar).
vela_restart() {
    if [ "${PAR:-}" = 1 ]; then
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "$1/system/decomposeParDict"
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > "$2" 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1)
    else
        "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    fi
}
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"

restart_copy() { # src dst time
    rm -rf "${2:?}"
    mkdir -p "$2"
    cp -r "$1/0" "$1/constant" "$1/system" "$1/$3" "$2/"
    fd -entry startFrom -set latestTime "$2/system/controlDict"
}

# A second restart, from the time an OpenFOAM restart wrote: having read
# p_0, v1912 also keeps T's old level and writes T_0, which the next restart
# takes for the old-old energy and density. The control removes it.
# restart_again <restarted case dir> <openfoam app> <restart time> <end time>
#               <tolerance> <fields...>
restart_again() {
    local c=$1 app=$2 tr=$3 te=$4 tol=$5 k
    shift 5
    echo "  second restart at $tr, compare at $te:"
    [ -f "$c/$tr/T_0" ] || { echo "  no T_0 written: the case does not test anything"; fail=1; return; }
    for k in of vela noT0; do
        restart_copy "$c" "${c}_$k" "$tr"
        fd -entry endTime -set "$te" "${c}_$k/system/controlDict"
    done
    rm -f "${c}_noT0/$tr/T_0"
    (cd "${c}_of" && $app > log.$app 2>&1) || { echo "  $app second restart failed"; fail=1; return; }
    for k in vela noT0; do
        vela_restart "${c}_$k" "${c}_$k/log.vela" || { echo "  vela second restart failed"; fail=1; return; }
    done
    python3 "$COMPARE" "${c}_of/$te" "${c}_vela/$te" "$tol" $fields || fail=1
    [ -f "${c}_vela/$te/T_0" ] || { echo "  vela did not write T_0"; fail=1; }
    if python3 "$COMPARE" "${c}_of/$te" "${c}_noT0/$te" "$tol" $fields > "${c}_noT0/compare.txt"; then
        echo "  must-fail control (no T_0): PASSED the comparison"
        cat "${c}_noT0/compare.txt"
        fail=1
    else
        echo "  must-fail control (no T_0): detected (as required)"
    fi
}

# restart_case <name> <case dir, meshed, 0 ready> <openfoam app> <restart time>
#              <end time> <tolerance> <fields...>
restart_case() {
    local name=$1 c=$2 app=$3 tr=$4 te=$5 tol=$6
    shift 6
    local fields="$*"
    echo "== $name ($app, restart at $tr, compare at $te)"
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry startTime -set 0 "$c/system/controlDict"
    fd -entry endTime -set "$te" "$c/system/controlDict"
    (cd "$c" && $app > log.$app 2>&1) || { echo "  $app failed"; tail "$c/log.$app"; fail=1; return; }
    # KIND=cn: the Crank-Nicolson ddt0 fields are what the restart must
    # read (the must-fail control removes them; the _0 files stay).
    local n0 pat='*_0' what='_0'
    [ "${KIND:-}" = cn ] && pat='ddt0(* *Ddt0(*' && what='ddt0'
    # PAT0: only these old-time files (the control removes just them).
    [ -n "${PAT0:-}" ] && pat=$PAT0 && what=$PAT0
    n0=$(cd "$c/$tr" && { ls -d -- $pat 2>/dev/null || true; } | tr "\n" " ")
    echo "  OpenFOAM's $what files at $tr: ${n0:-none}"
    [ -n "$n0" ] || { echo "  no $what files written: the case does not test anything"; fail=1; }

    local o="${c}_ofRestart" v="${c}_velaRestart" n="${c}_velaNo0" vc="${c}_vela" vr="${c}_velaSelf" ov="${c}_ofFromVela"
    restart_copy "$c" "$o" "$tr"
    (cd "$o" && $app > log.$app 2>&1) || { echo "  $app restart failed"; fail=1; return; }

    restart_copy "$c" "$v" "$tr"
    vela_restart "$v" "$v/log.vela" || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; return; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/$te" "$v/$te" "$tol" $fields || fail=1
    for f in $n0; do
        [ -f "$v/$te/$f" ] || { echo "  vela did not write $f"; fail=1; }
    done

    restart_copy "$c" "$n" "$tr"
    (cd "$n/$tr" && rm -f -- $pat)
    vela_restart "$n" "$n/log.vela" || { echo "  control run failed"; fail=1; return; }
    if python3 "$COMPARE" "$o/$te" "$n/$te" "$tol" $fields > "$n/compare.txt"; then
        echo "  must-fail control (no $what files): PASSED the comparison, so the gate cannot see them"
        cat "$n/compare.txt"
        fail=1
    else
        echo "  must-fail control (no $what files): detected (as required)"
    fi
    if [ -n "${AGAIN:-}" ]; then restart_again "$o" "$app" "$te" "$AGAIN" "$tol" $fields; fi

    rm -rf "${vc:?}"
    mkdir -p "$vc"
    cp -r "$c/0" "$c/constant" "$c/system" "$vc/"
    "$BUILD/vela" -strict -case "$vc" > "$vc/log.vela" 2>&1 || { echo "  vela run failed"; fail=1; return; }
    echo "  vela vs OpenFOAM, uninterrupted runs:"
    python3 "$COMPARE" "$c/$te" "$vc/$te" "$tol" $fields || fail=1
    restart_copy "$vc" "$vr" "$tr"
    "$BUILD/vela" -strict -case "$vr" > "$vr/log.vela" 2>&1 || { echo "  vela self-restart failed"; fail=1; return; }
    restart_copy "$vc" "$ov" "$tr"
    (cd "$ov" && $app > log.$app 2>&1) || { echo "  $app restart from vela output failed"; fail=1; return; }
    echo "  OpenFOAM and vela restarting from vela's output:"
    python3 "$COMPARE" "$ov/$te" "$vr/$te" "$tol" $fields || fail=1
    # Where OpenFOAM's own restart reproduces its uninterrupted run (no
    # state outside the written fields), vela's must do so bit for bit.
    local exact=1 f
    for f in $fields; do cmp -s "$c/$te/$f" "$o/$te/$f" || exact=0; done
    if [ "$exact" = 1 ]; then
        if diff -r -x uniform "$vc/$te" "$vr/$te" > /dev/null; then
            echo "  vela restart from its own output: identical to its uninterrupted run (as OpenFOAM's)"
        else
            echo "  vela restart from its own output: DIFFERS from its uninterrupted run (OpenFOAM's does not)"
            python3 "$COMPARE" "$vc/$te" "$vr/$te" 0 $fields || true
            fail=1
        fi
    else
        echo "  (OpenFOAM's restart differs from its uninterrupted run here (state it does not write), so vela's is not checked bit for bit)"
    fi
}

# ------------------------------------------------- laminar / kEpsilon channel
channel() { # dir turbulent(0|1)
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( (0 0 0) (1 0 0) (1 0.2 0) (0 0.2 0) (0 0 0.02) (1 0 0.02) (1 0.2 0.02) (0 0.2 0.02) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 8 1) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$c/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.01;
writeControl timeStep; writeInterval 1; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,k) Gauss upwind; div(phi,epsilon) Gauss upwind;
  div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
  "(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; } }
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian; nu 0.01;' > "$c/constant/transportProperties"
    echo 'FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }
  walls { type noSlip; } frontAndBack { type empty; } }' > "$c/0/U"
    echo 'FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }
  walls { type zeroGradient; } frontAndBack { type empty; } }' > "$c/0/p"
    if [ "$2" = 1 ]; then
        echo 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs off; }' > "$c/constant/turbulenceProperties"
        for f in k:0.01:"0 2 -2":kqRWallFunction epsilon:0.01:"0 2 -3":epsilonWallFunction; do
            IFS=: read -r name val dims wall <<< "$f"
            echo "FoamFile { version 2.0; format ascii; class volScalarField; object $name; }
dimensions [$dims 0 0 0 0]; internalField uniform $val;
boundaryField { inlet { type fixedValue; value uniform $val; } outlet { type zeroGradient; }
  walls { type $wall; value uniform $val; } frontAndBack { type empty; } }" > "$c/0/$name"
        done
        echo 'FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }
  walls { type nutkWallFunction; value uniform 0; } frontAndBack { type empty; } }' > "$c/0/nut"
    else
        echo 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType laminar;' > "$c/constant/turbulenceProperties"
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
}

case_on() { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ ${VELA_CASES} ]]; }

if case_on channel; then
    channel "$WORK/channel" 0
    restart_case channel "$WORK/channel" pimpleFoam 0.02 0.05 1e-10 U p
fi
# Adjustable time step: the first step after the restart keeps the written
# deltaT as its deltaT0 (OpenFOAM's Time saves the step it started with),
# though the step itself grows.
if case_on channelAdjustable; then
    channel "$WORK/channelAdjustable" 0
    for kv in "deltaT 0.001" "adjustTimeStep yes" "maxCo 0.5" "maxDeltaT 1"; do
        fd -entry "${kv%% *}" -set "${kv#* }" "$WORK/channelAdjustable/system/controlDict"
    done
    restart_case channelAdjustable "$WORK/channelAdjustable" pimpleFoam 0.0064416 0.00892992 1e-10 U p
fi
if case_on channelKEpsilon; then
    channel "$WORK/channelKEpsilon" 1
    restart_case channelKEpsilon "$WORK/channelKEpsilon" pimpleFoam 0.02 0.05 1e-10 U p k epsilon nut
fi
# The scalarTransport function object with a backward ddt: v1912 writes s_0
# with s and reads it on a restart (Vela wrote none and restarted with a
# first-order step: 5.6% off in pisoFoam LES pitzDaily). Control: s_0 removed.
if case_on channelScalarTransport; then
    c="$WORK/channelScalarTransport"
    channel "$c" 0
    echo 'FoamFile { version 2.0; format ascii; class volScalarField; object s; }
dimensions [0 0 0 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type fixedValue; value uniform 1; } outlet { type zeroGradient; }
  walls { type zeroGradient; } frontAndBack { type empty; } }' > "$c/0/s"
    echo 'functions { s1 { type scalarTransport; libs ("libsolverFunctionObjects.so"); field s;
  D 0.01; schemesField s; } }' >> "$c/system/controlDict"
    fd -entry divSchemes/div\(phi,s\) -set "Gauss linear" "$c/system/fvSchemes"
    fd -entry solvers/s -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }" "$c/system/fvSolution"
    # Ubuntu's v1912 build stops in dictionary::digest() when a function
    # object is created: a stub digest (as the function-object gate).
    shim=""
    if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
        mkdir -p "$WORK/shim"
        printf '%s\n' '#include <string.h>' \
            'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
            > "$WORK/shim/digest.c"
        cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
        shim="$WORK/shim/libdigest.so"
    fi
    LD_PRELOAD="$shim" PAT0=s_0 restart_case channelScalarTransport "$c" pimpleFoam 0.02 0.05 1e-10 U p s
fi
# Crank-Nicolson: ddt0(<field>) and ddtCorrDdt0(U|phi) carry the scheme's
# state. Restart at step 3 or later (phi_0 is first written at step 3).
cn() { fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$1/system/fvSchemes"; }
if case_on channelCN; then
    channel "$WORK/channelCN" 0
    cn "$WORK/channelCN"
    KIND=cn restart_case channelCN "$WORK/channelCN" pimpleFoam 0.03 0.05 1e-10 U p
fi
# The same restarted on two processors: the read ddt0 has the ghost slots
# too (it was zeroed before, 5e-2 off).
if case_on channelCNParallel && command -v mpirun > /dev/null; then
    channel "$WORK/channelCNParallel" 0
    cn "$WORK/channelCNParallel"
    PAR=1 KIND=cn restart_case channelCNParallel "$WORK/channelCNParallel" pimpleFoam 0.03 0.05 1e-10 U p
fi
if case_on channelKEpsilonCN; then
    channel "$WORK/channelKEpsilonCN" 1
    cn "$WORK/channelKEpsilonCN"
    KIND=cn restart_case channelKEpsilonCN "$WORK/channelKEpsilonCN" pimpleFoam 0.03 0.05 1e-10 U p k epsilon nut
fi

# ----------------------------------------------- rhoPimpleFoam sineWaveDamping
sine_wave() { # dir
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/compressible/rhoPimpleFoam/laminar/sineWaveDamping" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]*
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 2e-5 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    rm -f "$c/0/V"
    fd -entry 'solvers/"(U|h)"' -set "{ solver PBiCGStab; preconditioner DILU; }" "$c/system/fvSolution"
    tight "$c" p pFinal '"rho.*"' '"(U|h)"' '"(U|h)Final"'
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
}
# 250 steps to the restart (a developed wave), 10 after it.
if case_on sineWaveDamping; then
    sine_wave "$WORK/sineWaveDamping"
    AGAIN=0.00054 restart_case sineWaveDamping "$WORK/sineWaveDamping" rhoPimpleFoam 0.0005 0.00052 1e-9 U p T rho
fi
# The same on two processors with a massFlowRate flowRateInletVelocity
# inlet, which only the first processor holds: building the read U_0 after
# rho exists made the inlet's processor wait in the density sum for the
# other one (a hang).
if case_on sineWaveDampingFlowRateParallel && command -v mpirun > /dev/null; then
    c="$WORK/sineWaveDampingFlowRateParallel"
    sine_wave "$c"
    fd -entry boundaryField/inlet -set "{ type flowRateInletVelocity; massFlowRate constant 1e-4; value uniform (0 0 0); }" "$c/0/U"
    PAR=1 restart_case sineWaveDampingFlowRateParallel "$c" rhoPimpleFoam 0.0005 0.00052 1e-9 U p T rho
fi
if case_on sineWaveDampingCN; then
    sine_wave "$WORK/sineWaveDampingCN"
    cn "$WORK/sineWaveDampingCN"
    KIND=cn restart_case sineWaveDampingCN "$WORK/sineWaveDampingCN" rhoPimpleFoam 0.0005 0.00052 1e-9 U p T rho
fi

# ------------------------------- rhoPimpleFoam on a rotating AMI mixer, CN
# The mixerVesselAMI2D tutorial as a laminar gas with a heated rotor
# (rhoPimpleFoam, helmholtzResonance's thermo): Crank-Nicolson on a
# moving mesh keeps the face momentum's state in rhoUf_0 and
# ddtCorrDdt0(rhoUf) (fvcDdtUfCorr), which the control removes (a restart
# without them: U 1.2e-2 off; Vela read neither before 0.12.1).
rho_mixer() { # dir
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]* "$c/0"/{k,epsilon,nut}
    rm -f "$c/constant/transportProperties"
    cp "$TUT/compressible/rhoPimpleFoam/laminar/helmholtzResonance/constant/thermophysicalProperties" "$c/constant/"
    fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
    fd -entry RAS -remove "$c/constant/turbulenceProperties" || true
    fd -entry dimensions -set "[1 -1 -2 0 0 0 0]" "$c/0/p"
    fd -entry internalField -set "uniform 100000" "$c/0/p"
    cp "$c/0/p" "$c/0/T"
    sed -i 's/object  *p;/object      T;/' "$c/0/T"
    fd -entry dimensions -set "[0 0 0 1 0 0 0]" "$c/0/T"
    fd -entry internalField -set "uniform 300" "$c/0/T"
    fd -entry boundaryField/rotor -set "{ type fixedValue; value uniform 320; }" "$c/0/T"
    for f in p T; do  # (the AMI patches' values: the new internal field)
        for a in AMI1 AMI2; do fd -entry boundaryField/$a/value -set "$(foamDictionary -entry internalField -value "$c/0/$f")" "$c/0/$f"; done
    done
    fd -entry application -set rhoPimpleFoam "$c/system/controlDict"
    fd -entry deltaT -set 1e-3 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    cat > "$c/system/fvSchemes" <<'X'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default CrankNicolson 0.9; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,e) Gauss linearUpwind grad(e);
    div(phi,K) Gauss linear;
    div(phiv,p) Gauss linear;
    div(meshPhi,p) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    cat > "$c/system/fvSolution" <<'X'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(rho|rhoFinal)" { solver diagonal; }
    "(p|pFinal|pcorr|pcorrFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|e|UFinal|eFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
X
    (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1 &&
        topoSet > log.topoSet 2>&1) || { echo "mixer mesh failed"; exit 1; }
}
# 10 steps to the restart, 10 after it.
if case_on rhoMixerCN; then
    rho_mixer "$WORK/rhoMixerCN"
    PAT0='rhoUf_0 ddtCorrDdt0(rhoUf)' restart_case rhoMixerCN "$WORK/rhoMixerCN" rhoPimpleFoam 0.01 0.02 1e-8 U p T rho
fi

# ------------------------------- pimpleFoam movingCone, decomposed
# A moving mesh restarted on two processors: decomposePar hands each
# processor its part of V0 (the volumes before the last move), and the
# restart keeps it with the ghost slots (lost before: CN 1e-2 off,
# backward diverged).
moving_cone() { # dir ddt
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]*
    sed -i '/^functions/,/^}/d' "$c/system/controlDict"
    fd -entry ddtSchemes/default -set "$2" "$c/system/fvSchemes"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    # (A decomposed GAMG agglomerates per processor: PCG keeps the
    # solves independent of the decomposition.)
    fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; }" "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -set "{ solver PCG; preconditioner DIC; }" "$c/system/fvSolution"
    tight "$c" p pFinal '"pcorr.*"' U UFinal cellMotionUx
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
}
# v1912 decomposePar refuses moved points (only v2412 cases decompose
# them), so the case says v2412 and VelaCFD's serial restart is the
# reference: the decomposed restart must agree with it, and must not
# without the processors' V0.
moving_cone_par() { # name ddt
    local name=$1 c="$WORK/$1" k
    echo "== $name (vela restart at 1e-4 on two processors vs vela serial restart, at 2e-4)"
    moving_cone "$c" "$2"
    fd -entry endTime -set 1e-4 "$c/system/controlDict"
    # (after foamDictionary, which writes its own banner)
    as2412() { grep -rl "Version:" "$1/0" "$1/system" "$1/constant" | xargs sed -i 's/Version:  *v*[0-9.]*/Version:  2412/'; }
    as2412 "$c"
    "$BUILD/vela" -strict -case "$c" > "$c/log.first" 2>&1 || { echo "  first leg failed"; fail=1; return; }
    for k in ser par ctl; do
        restart_copy "$c" "${c}_$k" 0.0001
        fd -entry endTime -set 2e-4 "${c}_$k/system/controlDict"
        as2412 "${c}_$k"
    done
    "$BUILD/vela" -strict -case "${c}_ser" > "${c}_ser/log.run" 2>&1 || { echo "  serial restart failed"; fail=1; return; }
    for k in par ctl; do
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "${c}_$k/system/decomposeParDict"
        (cd "${c}_$k" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { echo "  decomposePar failed"; fail=1; return; }
        [ $k = ctl ] && rm -f "${c:?}_ctl"/processor*/0.0001/V0
        (cd "${c}_$k" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { echo "  decomposed restart ($k) failed"; fail=1; return; }
    done
    local te
    te=$(cd "${c}_ser" && ls -d [0-9]* | sort -g | tail -1)
    python3 "$COMPARE" "${c}_ser/$te" "${c}_par/$te" 1e-6 U p || fail=1
    if python3 "$COMPARE" "${c}_ser/$te" "${c}_ctl/$te" 1e-6 U p > "${c}_ctl/compare.txt"; then
        echo "  must-fail control (no V0 on the processors): NOT detected"
        fail=1
    else
        echo "  must-fail control (no V0 on the processors): detected (as required)"
    fi
}
if case_on movingConeBackwardParallel && command -v mpirun > /dev/null; then
    moving_cone_par movingConeBackwardParallel backward
fi
if case_on movingConeCNParallel && command -v mpirun > /dev/null; then
    moving_cone_par movingConeCNParallel "CrankNicolson 0.9"
fi

# ------------------------------- pimpleFoam planarContraction, laminar Maxwell
# The polymer stress's backward ddt: OpenFOAM writes and reads sigma_0.
planar_contraction() { # dir
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/laminar/planarContraction" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]*
    # (foamDictionary cannot read the #includeFunc in the functions block.)
    sed -i '/^functions/,/^}/d' "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 3 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; }" "$c/system/fvSolution"
    fd -entry 'solvers/"(U|sigma)"' -set "{ solver PBiCGStab; preconditioner DILU; }" "$c/system/fvSolution"
    tight "$c" p pFinal '"(U|sigma)"' '"(U|sigma)Final"'
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
}
if case_on planarContraction; then
    planar_contraction "$WORK/planarContraction"
    PAT0=sigma_0 restart_case planarContraction "$WORK/planarContraction" pimpleFoam 0.0006 0.0012 1e-9 U p sigma
fi
if case_on planarContractionCN; then
    planar_contraction "$WORK/planarContractionCN"
    cn "$WORK/planarContractionCN"
    PAT0='ddt0(sigma)' restart_case planarContractionCN "$WORK/planarContractionCN" pimpleFoam 0.0006 0.0012 1e-9 U p sigma
fi

# ----------------------------------------- interFoam damBreak, Crank-Nicolson
# ddt0(rho,U), ddtCorrDdt0(U|phi), and the alpha equation's off-centring
# (fixed time step: 30 steps to the restart, 20 after it).
dam_break() { # dir
    local c=$1 k
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0/alpha.water"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    sed -i '/#sinclude/d' "$c/system/controlDict"
    fd -entry deltaT -set 0.001 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 0.01 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    for k in '"alpha.water.*"' '"pcorr.*"' p_rgh p_rghFinal U; do
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
if case_on damBreakCN; then
    dam_break "$WORK/damBreakCN"
    cn "$WORK/damBreakCN"
    KIND=cn restart_case damBreakCN "$WORK/damBreakCN" interFoam 0.03 0.05 1e-8 U p_rgh alpha.water
fi

# A moving mesh (Crank-Nicolson): the open tank (no obstacle) whose right
# wall moves out (displacementLaplacian), as the multiphase gate's
# damBreakStretched. The restart also reads the mesh's V0 (V00 starts as
# it), Uf_0, meshPhiCN_0 (the off-centred mesh flux of the moving walls and
# makeRelative) and ddtCorrDdt0(Uf) (the flux correction uses Uf there).
dam_break_stretched() { # dir
    local c=$1
    dam_break "$c"
    cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.146;
vertices ((0 0 -0.05)(4 0 -0.05)(4 4 -0.05)(0 4 -0.05)(0 0 0.05)(4 0 0.05)(4 4 0.05)(0 4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (32 32 1) simpleGrading (1 1 1));
boundary (
 leftWall { type wall; faces ((0 4 7 3)); }
 rightWall { type wall; faces ((2 6 5 1)); }
 lowerWall { type wall; faces ((1 5 4 0)); }
 atmosphere { type patch; faces ((3 7 6 2)); }
 defaultFaces { type empty; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF
    (cd "$c" && rm -rf constant/polyMesh 0/alpha.water && blockMesh > log.blockMesh 2>&1 &&
        cp 0/alpha.water.orig 0/alpha.water && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    sed -i 's/type *noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh dynamicMotionSolverFvMesh;\nmotionSolverLibs (fvMotionSolvers);\nmotionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }\n' \
        > "$c/constant/dynamicMeshDict"
    cat > "$c/0/pointDisplacement" <<'EOF'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall { type fixedValue; value uniform (0 0 0); }
    rightWall { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.2 0 0))); }
    lowerWall { type slip; }
    atmosphere { type slip; }
    defaultFaces { type empty; }
}
EOF
    fd -entry 'solvers/"cellDisplacement.*"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
}
if case_on damBreakStretchedCN; then
    dam_break_stretched "$WORK/damBreakStretchedCN"
    cn "$WORK/damBreakStretchedCN"
    KIND=cn restart_case damBreakStretchedCN "$WORK/damBreakStretchedCN" interFoam 0.03 0.05 1e-8 U p_rgh alpha.water meshPhi Uf
fi

# interFoam's floatingObject tutorial (sixDoFRigidBodyMotion, kEpsilon), as
# the multiphase gate's floatingObjectCN: the body state restarts from
# uniform/sixDoFRigidBodyMotionState, and the restarted run first evaluates
# the moving wall at rest (v1912's initial CorrectPhi). v1912's reconstruct
# defect is emulated (VELA_EMULATE_V1912_ALIASING=3d). (meshPhi and
# pointDisplacement are still tiny at 0.025 s: compared relative to their
# maximum they only reach ~1e-6, from round-off of the body state.)
floating_object() { # dir
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/RAS/floatingObject" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1 && cp -r 0.orig 0 &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    cp "$c/constant/dynamicMeshDict.sixDoF" "$c/constant/dynamicMeshDict"
    python3 - "$c/constant/dynamicMeshDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"mass\s+#eval\{[^}]*\};", "mass 15;", s)
s = re.sub(r"momentOfInertia\s+#codeStream.*?#\};\s*\};", "momentOfInertia (0.3625 0.425 0.1625);", s, flags=re.S)
s = re.sub(r"\(\$Lx \$Ly \$Lz\)", "(0.3 0.2 0.5)", s)
s = re.sub(r"^\s*(Lx|Ly|Lz|rhoSolid)\s+[^;]*;\s*$", "", s, flags=re.M)
s = re.sub(r"^\s*rho\s+500;\s*$", "", s, flags=re.M)
open(p, "w").write(s)
PY
    sed -i '/^functions/,$d' "$c/system/controlDict"
    fd -entry deltaT -set 0.005 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry solvers -set '{
    "alpha.water.*" { nAlphaCorr 3; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
        alphaApplyPrevCorr yes; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 2000; }
    "(U|k|epsilon).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
}' "$c/system/fvSolution"
    fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
    fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
    for f in alpha.water k epsilon; do fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/$f"; done
    fd -entry boundaryField/atmosphere -set '{ type calculated; value uniform 0; }' "$c/0/nut"
    fd -entry PIMPLE/pRefPoint -add '(0.525 0.475 0.95)' "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -add 0 "$c/system/fvSolution"
}
if case_on floatingObjectCN; then
    floating_object "$WORK/floatingObjectCN"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$WORK/floatingObjectCN/system/fvSchemes"
    VELA_EMULATE_V1912_ALIASING=3d KIND=cn restart_case floatingObjectCN "$WORK/floatingObjectCN" interFoam 0.015 0.025 5e-8 \
        U p_rgh alpha.water k epsilon Uf
fi

# -------------------------------------------- buoyant solvers, hotRoom (RAS)
hot_room() { # dir app-dir
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/heatTransfer/$2/hotRoom" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c"/[1-9]* "$c"/0.[0-9]*
    fd -entry ddtSchemes/default -set backward "$c/system/fvSchemes"
    fd -entry deltaT -set 2 "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 5 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    if [ "$2" = buoyantPimpleFoam ]; then
        tight "$c" p_rgh p_rghFinal '"(U|h|e|k|epsilon|R)"' '"(U|h|e|k|epsilon|R)Final"'
    else
        tight "$c" p_rgh p_rghFinal '"(U|T|k|epsilon|R)"' '"(U|T|k|epsilon|R)Final"'
    fi
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    [ -f "$c/0/T" ] || cp "$c/0/T.orig" "$c/0/T"
    # lumpedMassWallTemperature is supported in multi-region cases only.
    if grep -q lumpedMassWallTemperature "$c/0/T"; then
        fd -entry boundaryField/ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "hotRoom preparation failed"; exit 1; }
}
if case_on hotRoomBuoyant; then
    hot_room "$WORK/hotRoomBuoyant" buoyantPimpleFoam
    AGAIN=30 restart_case hotRoomBuoyant "$WORK/hotRoomBuoyant" buoyantPimpleFoam 10 20 1e-7 U p_rgh p T k epsilon
fi
# The same restarted on two processors: vela decomposePar keeps the
# fixedFluxPressure gradient the restart time holds (it wrote a zero
# gradient before, 2e-2 off).
if case_on hotRoomBuoyantParallel && command -v mpirun > /dev/null; then
    hot_room "$WORK/hotRoomBuoyantParallel" buoyantPimpleFoam
    PAR=1 AGAIN=30 restart_case hotRoomBuoyantParallel "$WORK/hotRoomBuoyantParallel" buoyantPimpleFoam 10 20 1e-7 U p_rgh p T k epsilon
fi
if case_on hotRoomBoussinesq; then
    hot_room "$WORK/hotRoomBoussinesq" buoyantBoussinesqPimpleFoam
    restart_case hotRoomBoussinesq "$WORK/hotRoomBoussinesq" buoyantBoussinesqPimpleFoam 10 20 1e-8 U p_rgh T k epsilon
fi
if case_on hotRoomBuoyantCN; then
    hot_room "$WORK/hotRoomBuoyantCN" buoyantPimpleFoam
    cn "$WORK/hotRoomBuoyantCN"
    KIND=cn restart_case hotRoomBuoyantCN "$WORK/hotRoomBuoyantCN" buoyantPimpleFoam 10 20 1e-7 U p_rgh p T k epsilon
fi
if case_on hotRoomBoussinesqCN; then
    hot_room "$WORK/hotRoomBoussinesqCN" buoyantBoussinesqPimpleFoam
    cn "$WORK/hotRoomBoussinesqCN"
    KIND=cn restart_case hotRoomBoussinesqCN "$WORK/hotRoomBoussinesqCN" buoyantBoussinesqPimpleFoam 10 20 1e-8 U p_rgh T k epsilon
fi

# ------------------------------------------- twoPhaseEulerFoam bubbleColumn
# Crank-Nicolson 0.5 (0.9 makes the column unstable within 0.03 s), linear
# convection of the energy, converged solvers. Every ddt term of the momentum,
# energy, continuity and pressure equations and of DDtU keeps a ddt0 field;
# U.<phase>_0, alpha.<phase>_0, p_rgh_0 and p_0 carry the old-old levels.
# Ubuntu's v1912 twoPhaseEulerFoam and setFields abort in
# dictionary::digest() (SHA1 stream): a one-function shim replaces it.
eulerShim() {
    [ -f "$WORK/shim/libdigest.so" ] && return
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
}
twoPhaseEulerFoamShim() { LD_PRELOAD="$WORK/shim/libdigest.so" twoPhaseEulerFoam "$@"; }
bubble_column() { # dir
    local c=$1
    eulerShim
    rm -rf "$c"
    cp -r "$TUT/multiphase/twoPhaseEulerFoam/laminar/bubbleColumn" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 &&
        LD_PRELOAD="$WORK/shim/libdigest.so" setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry writeInterval -set 0.025 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    local s='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }'
    local p='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
    fd -entry solvers/p_rgh -set "$p" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$p" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$s" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$s" "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
}
if case_on bubbleColumnCN; then
    bubble_column "$WORK/bubbleColumnCN"
    KIND=cn restart_case bubbleColumnCN "$WORK/bubbleColumnCN" twoPhaseEulerFoamShim 0.025 0.05 5e-8 \
        alpha.air p_rgh p U.air U.water T.air T.water phi.air phi.water
fi

# ------------------------------- reactingTwoPhaseEulerFoam bubbleColumn (CN)
# The laminar tutorial with linear convection of e and K, CrankNicolson 0.5
# (0.9 makes it unstable in OpenFOAM itself) and converged solvers. As
# twoPhaseEulerFoam, plus ddt0(alpha.<phase>) of the pressure work and the
# set-up dpdt = fvc::ddt(p) (ddt0(p) exists before the first step).
reactingTwoPhaseEulerFoamShim() { LD_PRELOAD="$WORK/shim/libdigest.so" reactingTwoPhaseEulerFoam "$@"; }
reacting_bubble_column() { # dir [app (reactingTwoPhaseEulerFoam)]
    local c=$1
    eulerShim
    rm -rf "$c"
    cp -r "$TUT/multiphase/${2:-reactingTwoPhaseEulerFoam}/laminar/bubbleColumn" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && { [ ! -f 0/alpha.air.orig ] || cp 0/alpha.air.orig 0/alpha.air; } &&
        { [ ! -f 0/alpha.water.orig ] || cp 0/alpha.water.orig 0/alpha.water; } && blockMesh > log.blockMesh 2>&1 &&
        LD_PRELOAD="$WORK/shim/libdigest.so" setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 0.025 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    local s='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }'
    local p='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
    fd -entry solvers/p_rgh -set "$p" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$p" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$s" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$s" "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
}
if case_on reactingBubbleColumnCN; then
    reacting_bubble_column "$WORK/reactingBubbleColumnCN"
    KIND=cn restart_case reactingBubbleColumnCN "$WORK/reactingBubbleColumnCN" reactingTwoPhaseEulerFoamShim 0.025 0.05 \
        1e-7 alpha.air p_rgh p U.air U.water T.air T.water phi.air phi.water
fi

# ------------------- reactingTwoPhaseEulerFoam bubbleColumnEvaporating (CN)
# The interface-composition tutorial (water evaporating into air; species
# with the residual-alpha stabilisation pair) with upwind convection,
# CrankNicolson 0.2 (0.5 diverges in OpenFOAM itself) and converged solvers.
# Reads ddt0 and _0 of the gas species; the constructor's interface
# temperature uses the isothermal diameter's d0 (it is NO_READ), not
# d0 (p0/p)^(1/3) of the restart pressure.
if case_on reactingEvaporatingCN; then
    c="$WORK/reactingEvaporatingCN"
    eulerShim
    rm -rf "$c"
    cp -r "$TUT/multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumnEvaporating" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.gas.orig 0/alpha.gas && cp 0/alpha.liquid.orig 0/alpha.liquid &&
        blockMesh > log.blockMesh 2>&1 &&
        LD_PRELOAD="$WORK/shim/libdigest.so" setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 0.01 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    es='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }'
    ep='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
    fd -entry solvers/p_rgh -set "$ep" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$ep" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$es" "$c/system/fvSolution"
    fd -entry 'solvers/"(e|h).*"' -set "$es" "$c/system/fvSolution"
    fd -entry 'solvers/"Yi.*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; minIter 1; residualAlpha 1e-8; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss upwind;/; s/Gauss limitedLinear 1;/Gauss upwind;/' "$c/system/fvSchemes"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.2" "$c/system/fvSchemes"
    KIND=cn restart_case reactingEvaporatingCN "$c" reactingTwoPhaseEulerFoamShim 0.01 0.02 \
        1e-7 alpha.gas p_rgh p U.gas U.liquid T.gas T.liquid H2O.gas air.gas phi.gas phi.liquid
fi

# ------------------------ reactingMultiphaseEulerFoam bubbleColumn (CN)
# The laminar tutorial (air and water both transported) as above, with one
# alpha sub-cycle (with two, every sub-cycle re-stores alpha's old levels,
# so its _0 file is not read in effect). The virtual-mass pair asks for the
# water's first DUDt after fvm::ddt(U.air), and the air's after
# fvm::ddt(U.water): after a restart each use advances the read ddt0(U).
reactingMultiphaseEulerFoamShim() { LD_PRELOAD="$WORK/shim/libdigest.so" reactingMultiphaseEulerFoam "$@"; }
if case_on reactingMultiphaseBubbleColumnCN; then
    c="$WORK/reactingMultiphaseBubbleColumnCN"
    reacting_bubble_column "$c" reactingMultiphaseEulerFoam
    sed -i 's/nAlphaSubCycles 2;/nAlphaSubCycles 1;/' "$c/system/fvSolution"
    grep -q "nAlphaSubCycles 1;" "$c/system/fvSolution" || { echo "$c: sub-cycle edit failed"; exit 1; }
    KIND=cn restart_case reactingMultiphaseBubbleColumnCN "$c" reactingMultiphaseEulerFoamShim 0.025 0.05 \
        1e-7 alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water
fi

# ------------------------------------- multiphaseEulerFoam bubbleColumn (CN)
# The tutorial (two alpha sub-cycles) with linear momentum convection and
# CrankNicolson 0.9. ddt0(alpha.<phase>,U.<phase>), ddt0(U.<phase>) (shared
# by the virtual mass and DDtU) and the flux correction's ddtCorrDdt0(U.<phase>)
# and ddtCorrDdt0(phi.<phase>) keep the scheme's state; U.<phase>_0,
# alpha.<phase>_0 and phi.<phase>_0 the old-old levels.
multiphaseEulerFoamShim() { LD_PRELOAD="$WORK/shim/libdigest.so" multiphaseEulerFoam "$@"; }
multiphase_bubble_column() { # dir
    local c=$1
    eulerShim
    rm -rf "$c"
    cp -r "$TUT/multiphase/multiphaseEulerFoam/bubbleColumn" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.air.orig 0/alpha.air && cp 0/alpha.water.orig 0/alpha.water && blockMesh > log.blockMesh 2>&1 &&
        LD_PRELOAD="$WORK/shim/libdigest.so" setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry writeInterval -set 0.025 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    local p='{ solver PCG; preconditioner DIC; tolerance 1e-17; relTol 0; maxIter 3000; }'
    fd -entry solvers/p_rgh -set "$p" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$p" "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -set "$p" "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$c/system/fvSchemes"
}
if case_on multiphaseBubbleColumnCN; then
    multiphase_bubble_column "$WORK/multiphaseBubbleColumnCN"
    KIND=cn restart_case multiphaseBubbleColumnCN "$WORK/multiphaseBubbleColumnCN" multiphaseEulerFoamShim 0.025 0.05 \
        1e-8 alpha.air alpha.water p_rgh p U.air U.water phi.air phi.water
fi

# Time names after a restart from a directory written with more digits than
# timePrecision (1.361537399996853 at precision 6): OpenFOAM v2412 raises
# the precision to one that names the start directory (17 here: it tries 18
# down and stops when a lower one gives the same name), so the later
# directories are 1.3665373999968529, ... (names from v2412's icoFoam on
# this case; OpenFOAM 13 keeps the lowest precision that names it, 16).
# OpenFOAM v1912 keeps precision 6 (and then cannot read the fields), so
# VelaCFD's v1912 forms keep it too: that run is the control, its names must
# differ.
if case_on restartPrecision; then
    c="$WORK/restartPrecision"
    t0=1.361537399996853
    rm -rf "$c" "$c.v1912"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
    chmod -R u+w "$c"
    mv "$c/0" "$c/$t0"
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry timePrecision -set 6 "$c/system/controlDict"
    # (Last: foamDictionary rewrites the file with 6-digit numbers.)
    sed -i "s/^startTime .*/startTime $t0;/; s/^endTime .*/endTime 1.381537399996853;/" "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "restartPrecision: blockMesh failed"; exit 1; }
    cp -r "$c" "$c.v1912"
    (cd "$c" && VELA_OPENFOAM_DIALECT=v2412 "$BUILD/vela" > log.vela 2>&1) || { echo "restartPrecision: vela failed"; exit 1; }
    (cd "$c.v1912" && "$BUILD/vela" > log.vela 2>&1) || { echo "restartPrecision: vela (v1912) failed"; exit 1; }
    times() { (cd "$1" && ls -d [0-9]* | sort -g | tr '\n' ' '); }
    ref="$t0 1.3665373999968529 1.3715373999968528 1.3765373999968527 1.3815373999968525 "
    got=$(times "$c")
    control=$(times "$c.v1912")
    echo "   v2412:   $ref"
    echo "   VelaCFD: $got"
    echo "   VelaCFD (v1912 forms): $control"
    if [ "$got" != "$ref" ]; then
        echo "restartPrecision: FAILED (time directory names differ from v2412's)"
        fail=1
    elif [ "$control" = "$ref" ]; then
        echo "restartPrecision: control failed: the v1912 forms raised timePrecision too"
        fail=1
    else
        echo "restartPrecision: passed"
    fi
fi

# Steady restart with fixedFluxExtrapolatedPressure walls (the extrapolated
# HbyA gives them a gradient) and relaxed p: the wall value
# after p.relax() is not cell + gradient/deltaCoeffs, and OpenFOAM reads
# the written value back (value and gradient given) until the next
# evaluation; grad(p) in the first momentum equation sees it. Control:
# the restart time's wall `value` entries removed (OpenFOAM then starts
# from the cell values with a zero gradient; vela evaluates cell +
# gradient/deltaCoeffs, as it did for every restart before).
if case_on steadyFixedFlux; then
    c="$WORK/steadyFixedFlux"
    channel "$c" 1
    sed -i 's/^application .*/application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 10; deltaT 1;/' "$c/system/controlDict"
    sed -i 's/backward/steadyState/' "$c/system/fvSchemes"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' \
        'solvers { p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' \
        '  "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; } }' \
        'SIMPLE { nNonOrthogonalCorrectors 0; }' \
        'relaxationFactors { fields { p 0.3; } equations { U 0.7; k 0.7; epsilon 0.7; } }' > "$c/system/fvSolution"
    sed -i 's/walls { type zeroGradient; }/walls { type fixedFluxExtrapolatedPressure; value uniform 0; }/' "$c/0/p"
    echo "== steadyFixedFlux (simpleFoam, restart at 5, compare at 10)"
    (cd "$c" && simpleFoam > log.simpleFoam 2>&1) || { echo "  simpleFoam failed"; fail=1; }
    o="${c}_ofRestart" v="${c}_velaRestart" n="${c}_velaNoValue"
    restart_copy "$c" "$o" 5
    (cd "$o" && simpleFoam > log.simpleFoam 2>&1) || { echo "  simpleFoam restart failed"; fail=1; }
    restart_copy "$c" "$v" 5
    vela_restart "$v" "$v/log.vela" || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/10" "$v/10" 1e-9 U p k epsilon nut || fail=1
    restart_copy "$c" "$n" 5
    python3 - "$n/5/p" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, k = re.subn(r'(\n    walls\n    \{.*?)\n        value [^;]*;', r'\1', s, flags=re.S)
assert k == 1, "no walls value entry"
open(p, "w").write(s)
PY
    vela_restart "$n" "$n/log.vela" || { echo "  control run failed"; fail=1; }
    if python3 "$COMPARE" "$o/10" "$n/10" 1e-9 U p k epsilon nut > "$n/compare.txt"; then
        echo "  must-fail control (walls value removed): PASSED the comparison, so the gate cannot see it"
        fail=1
    else
        echo "  must-fail control (walls value removed): detected (as required)"
    fi
fi

# moveDynamicMesh restart with displacementSBRStress: its explicit part
# takes grad(cellDisplacement) before the cellMotion patches update, so the
# first step after a restart sees the patch values written at the restart
# time (OpenFOAM's fixedValue constructor reads them). Control: those
# values zeroed in the restart time's cellDisplacement.
if case_on sbrStressRestart; then
    c="$WORK/sbrStressRestart"
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( (0 0 0) (1 0 0) (1.1 0.4 0) (0 0.35 0) (0 0 0.3) (1 0 0.3) (1.1 0.4 0.3) (0 0.35 0.3) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 6 4) simpleGrading (1.5 1 1) );
boundary (
 top { type wall; faces ((3 7 6 2)); }
 fixedWalls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$c/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application moveDynamicMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 6; deltaT 1;
writeControl timeStep; writeInterval 3; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "cellDisplacement.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } }
EOF
    cat > "$c/constant/dynamicMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver displacementSBRStress;
displacementSBRStressCoeffs { diffusivity uniform; }
EOF
    echo 'FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { top { type oscillatingDisplacement; amplitude (0.02 0.05 0); omega 0.4; value uniform (0 0 0); }
  fixedWalls { type fixedValue; value uniform (0 0 0); } }' > "$c/0/pointDisplacement"
    echo "== sbrStressRestart (moveDynamicMesh, restart at 3, compare at 6)"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && moveDynamicMesh > log.moveDynamicMesh 2>&1) ||
        { echo "  moveDynamicMesh failed"; tail "$c/log.moveDynamicMesh"; fail=1; }
    o="${c}_ofRestart" v="${c}_velaRestart" n="${c}_velaNoValue"
    restart_copy "$c" "$o" 3
    (cd "$o" && moveDynamicMesh > log.moveDynamicMesh 2>&1) || { echo "  moveDynamicMesh restart failed"; fail=1; }
    restart_copy "$c" "$v" 3
    vela_restart "$v" "$v/log.vela" || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/6" "$v/6" 1e-9 cellDisplacement pointDisplacement || fail=1
    restart_copy "$c" "$n" 3
    python3 - "$n/3/cellDisplacement" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, k = re.subn(r'(\n    top\n    \{\s*type\s+cellMotion;)\s*value\s+nonuniform List<vector>\s*\d+\s*\(.*?\n\)\s*;',
               r'\1\n        value uniform (0 0 0);', s, flags=re.S)
assert k == 1, "no top value entry"
open(p, "w").write(s)
PY
    vela_restart "$n" "$n/log.vela" || { echo "  control run failed"; fail=1; }
    if python3 "$COMPARE" "$o/6" "$n/6" 1e-9 cellDisplacement pointDisplacement > "$n/compare.txt"; then
        echo "  must-fail control (top cellMotion values zeroed): PASSED the comparison, so the gate cannot see them"
        fail=1
    else
        echo "  must-fail control (top cellMotion values zeroed): detected (as required)"
    fi
fi

# solidDisplacementFoam with d2dt2 Euler (plateHole, steel, deltaT 2e-6):
# D_0 is written once D has an old-old level and, read at a restart, is the
# first step's old-old level (the 0.11 build started both levels from D: 42%
# off). Control: D_0 removed from the restart time.
if case_on solidTransientRestart; then
    c="$WORK/solidTransientRestart"
    rm -rf "${c:?}"
    cp -r "$TUT/stressAnalysis/solidDisplacementFoam/plateHole" "$c"
    sed -i 's/steadyState/Euler/' "$c/system/fvSchemes"
    sed -i 's/^endTime .*/endTime 1.6e-05;/; s/^deltaT .*/deltaT 2e-06;/; s/^writeInterval .*/writeInterval 4;/; s/^writePrecision .*/writePrecision 17;/' "$c/system/controlDict"
    python3 - "$c/system/fvSolution" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, k = re.subn(r'"\(D\|T\)"\s*\{[^}]*\}', '"(D|T)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }', s)
assert k == 1, "no (D|T) solver entry"
open(p, "w").write(s)
PY
    echo "== solidTransientRestart (solidDisplacementFoam d2dt2 Euler, restart at 8e-06, compare at 1.6e-05)"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && solidDisplacementFoam > log.run 2>&1) ||
        { echo "  solidDisplacementFoam failed"; tail "$c/log.run"; fail=1; }
    [ -f "$c/8e-06/D_0" ] || { echo "  OpenFOAM wrote no D_0 at 8e-06"; fail=1; }
    o="${c}_ofRestart" v="${c}_velaRestart" n="${c}_velaNoD0"
    restart_copy "$c" "$o" 8e-06
    (cd "$o" && solidDisplacementFoam > log.run 2>&1) || { echo "  solidDisplacementFoam restart failed"; fail=1; }
    restart_copy "$c" "$v" 8e-06
    vela_restart "$v" "$v/log.vela" || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/1.6e-05" "$v/1.6e-05" 1e-9 D D_0 sigma || fail=1
    restart_copy "$c" "$n" 8e-06
    rm -f "$n/8e-06/D_0"
    vela_restart "$n" "$n/log.vela" || { echo "  control run failed"; fail=1; }
    if python3 "$COMPARE" "$o/1.6e-05" "$n/1.6e-05" 1e-9 D sigma > "$n/compare.txt"; then
        echo "  must-fail control (no D_0): PASSED the comparison, so the gate cannot see it"
        fail=1
    else
        echo "  must-fail control (no D_0): detected (as required)"
    fi
fi

# interfaceTrackingFvMesh (contactAngleCavity, backward): U_0's
# freeSurfaceVelocity patch is read with a zero gradient (v1912: value =
# the cell value). Vela's own U_0 holds U's gradient, which Vela applied:
# restarting from Vela's files was 9e-3 off in cellMotionU, from
# OpenFOAM's (gradient 0) it was right. Control: U_0 removed.
if case_on contactAngleCavityRestart; then
    c="$WORK/contactAngleCavityRestart"
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/laminar/contactAngleCavity" "$c"
    chmod -R u+w "$c"
    for k in p pFinal U UFinal '"cellMotionU|cellMotionUFinal"'; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry libs -remove "$c/system/controlDict"
    fd -entry dynamicFvMeshLibs -add "(interfaceTrackingFvMesh)" "$c/constant/dynamicMeshDict"
    fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
    fd -entry writeInterval -set 5 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1) ||
        { echo "contactAngleCavityRestart: mesh generation failed"; fail=1; }
    shim=""
    if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
        mkdir -p "$WORK/shim"
        printf '%s\n' '#include <string.h>' \
            'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
            > "$WORK/shim/digest.c"
        cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
        shim="$WORK/shim/libdigest.so"
    fi
    LD_PRELOAD="$shim" PAT0=U_0 restart_case contactAngleCavityRestart "$c" pimpleFoam 0.0005 0.001 1e-7 U p phi meshPhi cellMotionU pointMotionU
fi
# solidEquilibriumDisplacementFoam restarted (beamEndLoad, iteration 5 of
# 10): OpenFOAM zeroes Dcorr at start-up (Dcorr *= 0.0) and so sigmaExp;
# Vela kept Dcorr = D and sigmaExp from grad(D) (right only at a start from
# rest: the restarted stress was 3x off). Control: OpenFOAM's uninterrupted
# run differs, so the case does test the restart's start-up state.
if case_on solidEquilibriumRestart; then
    c="$WORK/solidEquilibriumRestart"
    rm -rf "${c:?}"
    cp -r "$TUT/stressAnalysis/solidEquilibriumDisplacementFoam/beamEndLoad" "$c"
    sed -i 's/^writeInterval .*/writeInterval 5;/; s/^writePrecision .*/writePrecision 17;/' "$c/system/controlDict"
    python3 - "$c/system/fvSolution" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, k = re.subn(r'"\(D\|Dcorr\)"\s*\{[^}]*\}', '"(D|Dcorr)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }', s)
assert k == 1, "no (D|Dcorr) solver entry"
open(p, "w").write(s)
PY
    echo "== solidEquilibriumRestart (solidEquilibriumDisplacementFoam beamEndLoad, restart at 5, compare at 10)"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && solidEquilibriumDisplacementFoam > log.run 2>&1) ||
        { echo "  solidEquilibriumDisplacementFoam failed"; tail "$c/log.run"; fail=1; }
    o="${c}_ofRestart" v="${c}_velaRestart"
    restart_copy "$c" "$o" 5
    (cd "$o" && solidEquilibriumDisplacementFoam > log.run 2>&1) || { echo "  OpenFOAM restart failed"; fail=1; }
    restart_copy "$c" "$v" 5
    vela_restart "$v" "$v/log.vela" || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/10" "$v/10" 1e-8 D sigma sigmaEq || fail=1
    if python3 "$COMPARE" "$c/10" "$v/10" 1e-8 D sigma sigmaEq > "$v/compare_straight.txt"; then
        echo "  control (OpenFOAM's uninterrupted run): agrees too, so the case tests no restart state"
        fail=1
    else
        echo "  control (OpenFOAM's uninterrupted run): differs (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== restart gate passed"
