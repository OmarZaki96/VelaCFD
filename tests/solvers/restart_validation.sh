#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Restart gate: restarting from a written time with the backward ddt scheme.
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
# Cases: a laminar channel and the same channel with kEpsilon (pimpleFoam),
# rhoPimpleFoam sineWaveDamping, buoyantPimpleFoam and
# buoyantBoussinesqPimpleFoam hotRoom (backward everywhere). The VOF and
# Euler multiphase solvers support only Euler/Crank-Nicolson so far, where
# OpenFOAM writes no _0 fields.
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
restart_copy() { # src dst time
    rm -rf "${2:?}"
    mkdir -p "$2"
    cp -r "$1/0" "$1/constant" "$1/system" "$1/$3" "$2/"
    fd -entry startFrom -set latestTime "$2/system/controlDict"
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
    local n0
    n0=$(cd "$c/$tr" && ls -- *_0 2>/dev/null | tr '\n' ' ')
    echo "  OpenFOAM's old-time files at $tr: ${n0:-none}"
    [ -n "$n0" ] || { echo "  no _0 files written: the case does not test anything"; fail=1; }

    local o="${c}_ofRestart" v="${c}_velaRestart" n="${c}_velaNo0" vc="${c}_vela" vr="${c}_velaSelf" ov="${c}_ofFromVela"
    restart_copy "$c" "$o" "$tr"
    (cd "$o" && $app > log.$app 2>&1) || { echo "  $app restart failed"; fail=1; return; }

    restart_copy "$c" "$v" "$tr"
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "  vela restart failed"; tail "$v/log.vela"; fail=1; return; }
    echo "  vela restart vs OpenFOAM restart:"
    python3 "$COMPARE" "$o/$te" "$v/$te" "$tol" $fields || fail=1
    for f in $n0; do
        [ -f "$v/$te/$f" ] || { echo "  vela did not write $f"; fail=1; }
    done

    restart_copy "$c" "$n" "$tr"
    rm -f "$n/$tr"/*_0
    "$BUILD/vela" -strict -case "$n" > "$n/log.vela" 2>&1 || { echo "  control run failed"; fail=1; return; }
    if python3 "$COMPARE" "$o/$te" "$n/$te" "$tol" $fields > "$n/compare.txt"; then
        echo "  must-fail control (no _0 files): PASSED the comparison, so the gate cannot see them"
        cat "$n/compare.txt"
        fail=1
    else
        echo "  must-fail control (no _0 files): detected (as required)"
    fi

    rm -rf "${vc:?}"
    mkdir -p "$vc"
    cp -r "$c/0" "$c/constant" "$c/system" "$vc/"
    "$BUILD/vela" -strict -case "$vc" > "$vc/log.vela" 2>&1 || { echo "  vela run failed"; fail=1; return; }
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
        echo "  (OpenFOAM's restart differs from its uninterrupted run here: K and he restart without old levels)"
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
if case_on channelKEpsilon; then
    channel "$WORK/channelKEpsilon" 1
    restart_case channelKEpsilon "$WORK/channelKEpsilon" pimpleFoam 0.02 0.05 1e-10 U p k epsilon nut
fi

# ----------------------------------------------- rhoPimpleFoam sineWaveDamping
if case_on sineWaveDamping; then
    c="$WORK/sineWaveDamping"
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
    # 250 steps to the restart (a developed wave), 10 after it.
    restart_case sineWaveDamping "$c" rhoPimpleFoam 0.0005 0.00052 1e-9 U p T rho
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
    restart_case hotRoomBuoyant "$WORK/hotRoomBuoyant" buoyantPimpleFoam 10 20 1e-7 U p_rgh p T k epsilon
fi
if case_on hotRoomBoussinesq; then
    hot_room "$WORK/hotRoomBoussinesq" buoyantBoussinesqPimpleFoam
    restart_case hotRoomBoussinesq "$WORK/hotRoomBoussinesq" buoyantBoussinesqPimpleFoam 10 20 1e-8 U p_rgh T k epsilon
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== restart gate passed"
