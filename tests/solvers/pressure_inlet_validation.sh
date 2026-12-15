#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Pressure-driven velocity conditions and plenumPressure against OpenFOAM
# v1912:
#
#   helmholtz      rhoPimpleFoam helmholtzResonance, modelled plenum
#                  (plenumPressure p + pressureInletVelocity U, mass flux),
#                  40 steps; restart from OpenFOAM's 0.002 (written plenum
#                  state) to 0.004
#   sinePIV        rhoPimpleFoam sineWaveDamping (1000 cells, 300 steps)
#                  with the inlet pressureInletVelocity (as the tutorial's
#                  comment suggests) and the outlet
#                  pressureNormalInletOutletVelocity
#   sineDirected   the same with pressureDirectedInletVelocity and
#                  pressureDirectedInletOutletVelocity
#   tjUniform      pimpleFoam TJunction (coarsened, kEpsilon, 60 steps,
#                  volumetric flux): inlet pressureInletUniformVelocity
#   tjRotating     inlet pressureDirectedInletVelocity (slanted
#                  direction), outlet1 rotatingPressureInletOutletVelocity,
#                  outlet2 rotatingTotalPressure with
#                  pressureInletOutletVelocity
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest deviation of the reference from its offset (p:
# 1e5 for the compressible cases; T: 300). Must-fail control: the case with
# a changed condition parameter in the VelaCFD copy (plenum supply 1.001x,
# inletDirection, omega).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/pressure_inlet_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pressure_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/laminar/helmholtzResonance" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# tight name: every solver to tolerance 1e-14, relTol 0. Transport equations
# use PBiCGStab: Gauss-Seidel does not converge e in 5000 sweeps, and an
# unconverged smoother differs between Vela (multicolour) and OpenFOAM.
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        if ! [[ $k =~ ^\"?\(?(p|rho|p_rgh) ]]; then
            fd -entry "solvers/$k/solver" -set PBiCGStab "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DILU "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        elif [ "$(foamDictionary -entry "solvers/$k/solver" -value "$1/system/fvSolution")" = GAMG ]; then
            # GAMG does not reach 1e-14 in 5000 cycles here.
            fd -entry "solvers/$k/solver" -set PCG "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DIC "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        fi
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
    done
}
# common name endTime writeInterval
common() {
    local c=$1
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    tight "$c"
}

cases=()
declare -A appOf=() endOf=() fieldsOf=() controlOf=()

# --- helmholtz -----------------------------------------------------------------
c="$WORK/helmholtz"
rm -rf "${c:?}"
cp -r "$TUT/compressible/rhoPimpleFoam/laminar/helmholtzResonance" "$c"
chmod -R u+w "$c"
(cd "$c/system" && rm -f blockMeshDict.caseBlocks blockMeshDict.caseBoundary &&
    cp blockMeshDict.modelledBlocks blockMeshDict.caseBlocks &&
    cp blockMeshDict.modelledBoundary blockMeshDict.caseBoundary)
common "$c" 0.004 20
# limitedLinear flips on round-off in the uniform initial fields: upwind.
sed -i -E 's/Gauss limitedLinearV? 1;/Gauss upwind;/' "$c/system/fvSchemes"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "helmholtz: blockMesh failed"; exit 1; }
cases+=(helmholtz)
appOf[helmholtz]=rhoPimpleFoam
endOf[helmholtz]=0.004
# T relative to 300 K would ask e for 1e-14 of its size: compare T itself.
fieldsOf[helmholtz]="p@1e5 U T"
controlOf[helmholtz]="0/p boundaryField.plenum.supplyMassFlowRate 0.0001001"

# --- sineWaveDamping variants --------------------------------------------------
sineCase() { # name inletU outletU
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$TUT/compressible/rhoPimpleFoam/laminar/sineWaveDamping" "$c"
    chmod -R u+w "$c"
    # Shortened to 0.2 m so that the wave reaches the outlet condition.
    sed -i -E 's/1\.25/0.1/g; s/\(1000 1 1\)/(200 1 1)/' "$c/system/blockMeshDict"
    common "$c" 0.0012 600
    fd -entry boundaryField.inlet -set "$2" "$c/0/U"
    fd -entry boundaryField.outlet -set "$3" "$c/0/U"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cases+=("$1")
    appOf[$1]=rhoPimpleFoam
    endOf[$1]=0.0012
    fieldsOf[$1]="p@101325 U T@300"
}
sineCase sinePIV "{ type pressureInletVelocity; value uniform (0 0 0); }" \
    "{ type pressureNormalInletOutletVelocity; value uniform (0 0 0); }"
controlOf[sinePIV]="0/p boundaryField.outlet.lInf 2.26"
sineCase sineDirected "{ type pressureDirectedInletVelocity; inletDirection uniform (2 0 0); value uniform (0 0 0); }" \
    "{ type pressureDirectedInletOutletVelocity; inletDirection uniform (1 0 0); value uniform (0 0 0); }"
# (Scaling inletDirection changes nothing: v1912 divides by n.d.)
controlOf[sineDirected]="0/p boundaryField.inlet.uniformValueCoeffs.scale constant 50.05"

# --- TJunction variants --------------------------------------------------------
tjCase() { # name inletU outlet1U outlet2U outlet2p
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/RAS/TJunction" "$c"
    chmod -R u+w "$c"
    rm -f "$c/0/s"
    sed -i -E 's/\(50 5 5\)/(20 5 5)/; s/\(5 50 5\)/(5 20 5)/g' "$c/system/blockMeshDict"
    common "$c" 0.06 60
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    sed -i -E 's/Gauss limitedLinearV? 1;/Gauss upwind;/' "$c/system/fvSchemes"
    fd -entry boundaryField.inlet -set "$2" "$c/0/U"
    fd -entry boundaryField.outlet1 -set "$3" "$c/0/U"
    fd -entry boundaryField.outlet2 -set "$4" "$c/0/U"
    [ -z "$5" ] || fd -entry boundaryField.outlet2 -set "$5" "$c/0/p"
    # The outlets fix p: no reference level (Vela -strict refuses unread keys).
    foamDictionary -entry PIMPLE/pRefCell -remove "$c/system/fvSolution" >/dev/null
    foamDictionary -entry PIMPLE/pRefValue -remove "$c/system/fvSolution" >/dev/null
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cases+=("$1")
    appOf[$1]=pimpleFoam
    endOf[$1]=0.06
    fieldsOf[$1]="p U k epsilon"
}
io="{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }"
tjCase tjUniform "{ type pressureInletUniformVelocity; value uniform (0 0 0); }" "$io" "$io" ""
controlOf[tjUniform]="0/p boundaryField.outlet1.value uniform 10.01"
tjCase tjRotating "{ type pressureDirectedInletVelocity; inletDirection uniform (1 0.3 0.1); value uniform (0 0 0); }" \
    "{ type rotatingPressureInletOutletVelocity; omega (0 0 50); value uniform (0 0 0); }" \
    "{ type pressureInletOutletVelocity; value uniform (0 0 0); }" \
    "{ type rotatingTotalPressure; p0 uniform 0; omega (0 0 50); value uniform 0; }"
controlOf[tjRotating]="0/U boundaryField.outlet1.omega (0 0 50.05)"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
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
    if [ "$name" = helmholtz ]; then
        # Restart from OpenFOAM's 0.002: the plenum state comes from the
        # written condition. Compared with an OpenFOAM restart (OpenFOAM's
        # own restart differs from its continuous run by 1e-5).
        r="${v}_restart"
        ro="${c}_restart"
        rm -rf "$ro"
        mkdir -p "$r" "$ro"
        cp -r "$c/constant" "$c/system" "$c/0.002" "$r/"
        cp -r "$c/constant" "$c/system" "$c/0.002" "$ro/"
        fd -entry startTime -set 0.002 "$r/system/controlDict"
        fd -entry startTime -set 0.002 "$ro/system/controlDict"
        (cd "$ro" && $app > "log.$app" 2>&1) || { echo "$name: $app restart failed"; exit 1; }
        vela "$r" "$r/log.vela" || { echo "$name: vela restart failed"; tail "$r/log.vela"; fail=1; continue; }
        echo "== $name restart from 0.002 (t = $t)"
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
