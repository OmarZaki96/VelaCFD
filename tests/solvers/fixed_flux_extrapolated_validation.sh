#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# fixedFluxExtrapolatedPressure against OpenFOAM v1912: a fixedFluxPressure
# whose patches keep HbyA's own (extrapolated) boundary values in
# constrainHbyA, so the pressure gradient there carries the momentum
# predictor's wall-normal flux. One case per pressure-equation family:
#
#   tjFFE       pimpleFoam TJunction (20-cell arms, kEpsilon, 40 steps):
#               p fixedFluxExtrapolatedPressure on the walls
#   cavityRhoFFE rhoPimpleFoam helmholtzResonance (resolved plenum, 30
#               steps): p fixedFluxExtrapolatedPressure on the walls
#   hotRoomFFE  buoyantPimpleFoam hotRoom (10x5x10, 5 steps of 0.2 s):
#               p_rgh fixedFluxExtrapolatedPressure on all walls
#   damBreakFFE interFoam damBreak (10 steps of 1e-3 s): p_rgh
#               fixedFluxExtrapolatedPressure on the walls
#
# The fields of the last time are compared: the largest difference below
# 1e-8 (interFoam 2e-7) times the largest deviation of the reference from
# its offset.
# Must-fail control: fixedFluxPressure instead in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/fixed_flux_extrapolated_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fixed_flux_extrapolated_validation.sh <build-dir> [work-dir]}" && pwd)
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
        # The alpha solution keeps its own solver (MULES settings).
        [[ $k =~ alpha ]] && continue
        if ! [[ $k =~ ^\"?\(?(p|rho|p_rgh|pcorr) ]]; then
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
ffe() { echo "{ type fixedFluxExtrapolatedPressure; value uniform $1; }"; }

cases=()
declare -A appOf=() endOf=() fieldsOf=() controlOf=() tolOf=()

# --- TJunction (pimpleFoam) ---------------------------------------------------------
c="$WORK/tjFFE"
rm -rf "${c:?}"
cp -r "$TUT/incompressible/pimpleFoam/RAS/TJunction" "$c"
chmod -R u+w "$c"
rm -f "$c/0/s"
sed -i -E 's/\(50 5 5\)/(20 5 5)/; s/\(5 50 5\)/(5 20 5)/g' "$c/system/blockMeshDict"
common "$c" 0.04 40
fd -entry deltaT -set 1e-3 "$c/system/controlDict"
fd -entry boundaryField.defaultFaces -set "$(ffe 0)" "$c/0/p"
# p is fixed on the outlets: no reference cell.
foamDictionary -entry PIMPLE/pRefCell -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
foamDictionary -entry PIMPLE/pRefValue -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "tjFFE: blockMesh failed"; exit 1; }
cases+=(tjFFE)
appOf[tjFFE]=pimpleFoam
endOf[tjFFE]=0.04
fieldsOf[tjFFE]="p U k epsilon"
controlOf[tjFFE]="0/p boundaryField.defaultFaces.type fixedFluxPressure"

# --- helmholtzResonance (rhoPimpleFoam) -----------------------------------------------
c="$WORK/cavityRhoFFE"
rm -rf "${c:?}"
cp -r "$TUT/compressible/rhoPimpleFoam/laminar/helmholtzResonance" "$c"
chmod -R u+w "$c"
(cd "$c/system" && rm -f blockMeshDict.caseBlocks blockMeshDict.caseBoundary &&
    cp blockMeshDict.resolvedBlocks blockMeshDict.caseBlocks &&
    cp blockMeshDict.resolvedBoundary blockMeshDict.caseBoundary)
common "$c" 0.003 30
fd -entry boundaryField.wall -set "$(ffe 1e5)" "$c/0/p"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "cavityRhoFFE: blockMesh failed"; exit 1; }
cases+=(cavityRhoFFE)
appOf[cavityRhoFFE]=rhoPimpleFoam
endOf[cavityRhoFFE]=0.003
fieldsOf[cavityRhoFFE]="p@1e5 U T"
controlOf[cavityRhoFFE]="0/p boundaryField.wall.type fixedFluxPressure"

# --- hotRoom (buoyantPimpleFoam) -------------------------------------------------------
c="$WORK/hotRoomFFE"
rm -rf "${c:?}"
cp -r "$TUT/heatTransfer/buoyantPimpleFoam/hotRoom" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
cp -r "$c/0.orig" "$c/0"
# The ceiling's lumpedMassWallTemperature is for multi-region cases in
# VelaCFD: a fixed 300 K instead.
fd -entry boundaryField.ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
for w in floor ceiling fixedWalls; do fd -entry "boundaryField.$w" -set "$(ffe 1e5)" "$c/0/p_rgh"; done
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
common "$c" 1 5
(cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "hotRoomFFE: mesh/setFields failed"; exit 1; }
cases+=(hotRoomFFE)
appOf[hotRoomFFE]=buoyantPimpleFoam
endOf[hotRoomFFE]=1
fieldsOf[hotRoomFFE]="T U p_rgh@1e5 p@1e5"
controlOf[hotRoomFFE]="0/p_rgh boundaryField.fixedWalls.type fixedFluxPressure"

# --- damBreak (interFoam) -----------------------------------------------------------
c="$WORK/damBreakFFE"
rm -rf "${c:?}"
cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
[ -f "$c/0/alpha.water.orig" ] && cp "$c/0/alpha.water.orig" "$c/0/alpha.water"
for w in leftWall rightWall lowerWall; do fd -entry "boundaryField.$w" -set "$(ffe 0)" "$c/0/p_rgh"; done
fd -entry deltaT -set 1e-3 "$c/system/controlDict"
common "$c" 0.01 10
(cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "damBreakFFE: mesh/setFields failed"; exit 1; }
cases+=(damBreakFFE)
appOf[damBreakFFE]=interFoam
endOf[damBreakFFE]=0.01
fieldsOf[damBreakFFE]="alpha.water U p_rgh p"
# MULES limiter switches amplify round-off: interFoam gates use 2e-7.
tolOf[damBreakFFE]=2e-7
controlOf[damBreakFFE]="0/p_rgh boundaryField.lowerWall.type fixedFluxPressure"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    app=${appOf[$name]}
    t=${endOf[$name]}
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    tol=${tolOf[$name]:-1e-8}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" ${fieldsOf[$name]} || fail=1
    read -r file key val <<<"${controlOf[$name]}"
    fd -entry "$key" -set "$val" "${v}_control/$file"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" ${fieldsOf[$name]} > "${v}_control/compare.txt" 2>&1; then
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
