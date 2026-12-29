#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# General-purpose boundary conditions against OpenFOAM v1912:
#
#   tjGeneral    pimpleFoam TJunction (20-cell arms, kEpsilon, 60 steps):
#                inlet U uniformNormalFixedValue (table, ramp), k
#                fixedProfile across the inlet, epsilon
#                outletMappedUniformInlet (mean of outlet1); outlet1 U
#                matchedFlowRateOutletVelocity, k fixedMeanOutletInlet,
#                epsilon uniformFixedGradient (table); outlet2 closed
#   helmholtzTT  rhoPimpleFoam helmholtzResonance (resolved plenum, 40
#                steps): outlet p fixedMeanOutletInlet, inlet and outlet
#                T inletOutletTotalTemperature
#   helmholtzFixedMean the tutorial's fixedMean outlet p, VelaCFD on 4
#                processors (simple 4 1 1: three hold no outlet faces),
#                compared after reconstructPar
#   helmholtzSyringe the same with the outlet p syringePressure (the
#                syringe drawn out over the run; restart from OpenFOAM's
#                0.002 with the written ams)
#   hotRoomHydro buoyantPimpleFoam hotRoom (10x5x10, 5 steps of 0.2 s):
#                side walls p_rgh uniformDensityHydrostaticPressure,
#                evaluated at start (no value entry)
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest deviation of the reference from its offset.
# Must-fail control: a changed condition parameter in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/general_bc_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: general_bc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/RAS/TJunction" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# tight case: every solver to 1e-14 (PBiCGStab for transport equations,
# PCG for GAMG pressure solvers: neither Gauss-Seidel nor GAMG gets there).
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
        if ! [[ $k =~ ^\"?\(?(p|rho|p_rgh) ]]; then
            fd -entry "solvers/$k/solver" -set PBiCGStab "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DILU "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        elif [ "$(foamDictionary -entry "solvers/$k/solver" -value "$1/system/fvSolution")" = GAMG ]; then
            fd -entry "solvers/$k/solver" -set PCG "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DIC "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        fi
    done
}
# common case endTime writeInterval(steps)
common() {
    local c=$1
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    # limitedLinear flips on round-off in uniform initial fields: upwind.
    sed -i -E 's/Gauss limitedLinearV? 1;/Gauss upwind;/' "$c/system/fvSchemes"
    tight "$c"
}

cases=()
declare -A parOf appOf=() endOf=() fieldsOf=() controlOf=() restartOf=()

# --- TJunction -------------------------------------------------------------------
c="$WORK/tjGeneral"
rm -rf "${c:?}"
cp -r "$TUT/incompressible/pimpleFoam/RAS/TJunction" "$c"
chmod -R u+w "$c"
rm -f "$c/0/s"
sed -i -E 's/\(50 5 5\)/(20 5 5)/; s/\(5 50 5\)/(5 20 5)/g' "$c/system/blockMeshDict"
common "$c" 0.06 60
# outlet2 is closed: with the outflow of outlet1 matched to the inflow, an
# open outlet2 would carry a round-off flux whose inflow faces are chaotic.
# The pressure takes its level from pRefCell.
fd -entry boundaryField.inlet -set "{ type uniformNormalFixedValue; uniformValue table ((0 -1) (0.06 -2)); ramp table ((0 0.5) (0.03 1) (1 1)); }" "$c/0/U"
fd -entry boundaryField.outlet1 -set "{ type matchedFlowRateOutletVelocity; inletPatch inlet; value uniform (0 0 0); }" "$c/0/U"
fd -entry boundaryField.outlet2 -set "{ type noSlip; }" "$c/0/U"
fd -entry boundaryField.inlet -set "{ type zeroGradient; }" "$c/0/p"
fd -entry boundaryField.outlet1 -set "{ type zeroGradient; }" "$c/0/p"
fd -entry boundaryField.outlet2 -set "{ type zeroGradient; }" "$c/0/p"
fd -entry boundaryField.outlet2 -set "{ type zeroGradient; }" "$c/0/k"
fd -entry boundaryField.outlet2 -set "{ type zeroGradient; }" "$c/0/epsilon"
fd -entry boundaryField.inlet -set "{ type fixedProfile; profile table ((-0.01 0.1) (0 0.3) (0.01 0.1)); direction (0 1 0); origin 0; }" "$c/0/k"
fd -entry boundaryField.outlet1 -set "{ type fixedMeanOutletInlet; meanValue constant 0.15; value uniform 0.2; }" "$c/0/k"
fd -entry boundaryField.inlet -set "{ type outletMappedUniformInlet; outletPatch outlet1; value uniform 200; }" "$c/0/epsilon"
fd -entry boundaryField.outlet1 -set "{ type uniformFixedGradient; uniformGradient table ((0 0) (0.06 100)); }" "$c/0/epsilon"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "tjGeneral: blockMesh failed"; exit 1; }
cases+=(tjGeneral)
appOf[tjGeneral]=pimpleFoam
endOf[tjGeneral]=0.06
fieldsOf[tjGeneral]="p U k epsilon"
controlOf[tjGeneral]="0/k boundaryField.outlet1.meanValue constant 0.1502"

# --- helmholtzResonance (resolved plenum) ------------------------------------------
c="$WORK/helmholtzTT"
rm -rf "${c:?}"
cp -r "$TUT/compressible/rhoPimpleFoam/laminar/helmholtzResonance" "$c"
chmod -R u+w "$c"
(cd "$c/system" && rm -f blockMeshDict.caseBlocks blockMeshDict.caseBoundary &&
    cp blockMeshDict.resolvedBlocks blockMeshDict.caseBlocks &&
    cp blockMeshDict.resolvedBoundary blockMeshDict.caseBoundary)
common "$c" 0.004 40
fd -entry boundaryField.outlet -set "{ type fixedMeanOutletInlet; meanValue constant 1e5; value uniform 1e5; }" "$c/0/p"
fd -entry boundaryField.outlet -set "{ type inletOutletTotalTemperature; gamma 1.4; T0 uniform 300; }" "$c/0/T"
# The inlet (always inflow) exercises the total-temperature branch.
fd -entry boundaryField.inlet -set "{ type inletOutletTotalTemperature; gamma 1.4; T0 uniform 300; value uniform 300; }" "$c/0/T"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "helmholtzTT: blockMesh failed"; exit 1; }
cases+=(helmholtzTT)
appOf[helmholtzTT]=rhoPimpleFoam
endOf[helmholtzTT]=0.004
# T relative to 300 K would ask e for 1e-14 of its size: compare T itself.
fieldsOf[helmholtzTT]="p@1e5 U T"
controlOf[helmholtzTT]="0/T boundaryField.inlet.T0 uniform 300.3"

# --- fixedMean decomposed (helmholtzResonance, resolved) ---------------------------
# The tutorial's own outlet: fixedMean p. VelaCFD runs it on 4 processors
# (simple 4 1 1) where only one processor holds outlet faces and the others
# read an empty value list; the mean is a reduction over all of them.
c="$WORK/helmholtzFixedMean"
rm -rf "${c:?}"
cp -r "$WORK/helmholtzTT" "$c"
rm -rf "$c"/0.0* "$c"/log.rhoPimpleFoam
fd -entry boundaryField.outlet -set "{ type fixedMean; meanValue constant 1e5; value uniform 1e5; }" "$c/0/p"
cat > "$c/system/decomposeParDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 4;
method simple;
coeffs { n (4 1 1); delta 0.001; }
EOF
cases+=(helmholtzFixedMean)
appOf[helmholtzFixedMean]=rhoPimpleFoam
endOf[helmholtzFixedMean]=0.004
fieldsOf[helmholtzFixedMean]="p@1e5 U T"
controlOf[helmholtzFixedMean]="0/p boundaryField.outlet.meanValue constant 100010"
parOf[helmholtzFixedMean]=4

# --- syringe (helmholtzResonance, resolved) -------------------------------------
c="$WORK/helmholtzSyringe"
rm -rf "${c:?}"
cp -r "$WORK/helmholtzTT" "$c"
rm -rf "$c"/0.0* "$c"/log.rhoPimpleFoam
fd -entry writeInterval -set 20 "$c/system/controlDict"
# The outlet is a syringe drawn out over the run (mass flux: ams += dt sum(phi)).
fd -entry boundaryField.outlet -set "{ type syringePressure; Ap 4e-4; Sp 0.5; VsI 1e-4; tas 0; tae 0.001; tds 0.002; tde 0.003; psI 1e5; psi 1.1613e-5; ams 0; value uniform 1e5; }" "$c/0/p"
cases+=(helmholtzSyringe)
appOf[helmholtzSyringe]=rhoPimpleFoam
endOf[helmholtzSyringe]=0.004
fieldsOf[helmholtzSyringe]="p@1e5 U T"
controlOf[helmholtzSyringe]="0/p boundaryField.outlet.Sp 0.5005"
restartOf[helmholtzSyringe]=0.002

# --- hotRoom -----------------------------------------------------------------------
c="$WORK/hotRoomHydro"
rm -rf "${c:?}"
cp -r "$TUT/heatTransfer/buoyantPimpleFoam/hotRoom" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
cp -r "$c/0.orig" "$c/0"
# The ceiling's lumpedMassWallTemperature is for multi-region cases in
# VelaCFD: a fixed 300 K instead.
fd -entry boundaryField.ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
fd -entry boundaryField.fixedWalls -set "{ type uniformDensityHydrostaticPressure; rho 1.16; pRefValue 1e5; pRefPoint (0 0 0); }" "$c/0/p_rgh"
sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) (10 5 10)/" "$c/system/blockMeshDict"
cat > "$c/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue T 300 );
regions
(
    boxToCell { box (3 0 2) (6 6 5); fieldValues ( volScalarFieldValue T 600 ); }
    boxToFace { box (4.5 -1000 4.5) (5.5 1e-5 5.5); fieldValues ( volScalarFieldValue T 600 ); }
);
EOF
fd -entry deltaT -set 0.2 "$c/system/controlDict"
# p_rgh is fixed on the walls: no reference cell.
foamDictionary -entry PIMPLE/pRefCell -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
foamDictionary -entry PIMPLE/pRefValue -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
common "$c" 1 5
(cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "hotRoomHydro: mesh/setFields failed"; exit 1; }
cases+=(hotRoomHydro)
appOf[hotRoomHydro]=buoyantPimpleFoam
endOf[hotRoomHydro]=1
fieldsOf[hotRoomHydro]="T U p_rgh@1e5 p@1e5"
controlOf[hotRoomHydro]="0/p_rgh boundaryField.fixedWalls.rho 1.17"

# --- run and compare ----------------------------------------------------------
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
# Decomposed cases (parOf) run on that many processors and are compared
# after reconstructPar.
vela() {
    local np=${parOf[$(basename "${1%_control}" | sed 's/_vela$//')]:-}
    if [ -z "$np" ]; then "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; return; fi
    "$BUILD/vela" decomposePar -case "$1" > "$1/log.decomposePar" 2>&1 &&
        $MPIRUN -np "$np" "$BUILD/vela" -strict -parallel -case "$1" > "$2" 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime -case "$1" > "$1/log.reconstructPar" 2>&1
}
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    app=${appOf[$name]}
    t=${endOf[$name]}
    rm -rf "${v:?}" "${v:?}_control" "${v:?}_restart"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 ${fieldsOf[$name]} || fail=1
    if [ -n "${restartOf[$name]:-}" ]; then
        # Restart from OpenFOAM's written state, compared with an OpenFOAM
        # restart.
        t0=${restartOf[$name]}
        r="${v}_restart"
        ro="${c}_restart"
        rm -rf "$r" "$ro"
        mkdir -p "$r" "$ro"
        cp -r "$c/constant" "$c/system" "$c/$t0" "$r/"
        cp -r "$c/constant" "$c/system" "$c/$t0" "$ro/"
        fd -entry startTime -set "$t0" "$r/system/controlDict"
        fd -entry startTime -set "$t0" "$ro/system/controlDict"
        (cd "$ro" && $app > "log.$app" 2>&1) || { echo "$name: $app restart failed"; exit 1; }
        vela "$r" "$r/log.vela" || { echo "$name: vela restart failed"; tail "$r/log.vela"; fail=1; continue; }
        echo "== $name restart from $t0 (t = $t)"
        python3 "$COMPARE" "$r/$t" "$ro/$t" 1e-8 ${fieldsOf[$name]} || fail=1
    fi
    read -r file key val <<<"${controlOf[$name]}"
    fd -entry "$key" -set "$val" "${v}_control/$file"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 ${fieldsOf[$name]} > "${v}_control/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    elif grep -q FAILED "${v}_control/compare.txt"; then
        echo "  must-fail control: detected (as required)"
    else
        echo "  must-fail control: the comparison did not run"
        cat "${v}_control/compare.txt"
        fail=1
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi
