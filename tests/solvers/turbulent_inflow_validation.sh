#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Synthetic-turbulence inlets against OpenFOAM v1912. The random eddies are
# drawn from v1912's random stream, so the fields must agree to round-off.
#
#   channelDFSEM  pimpleFoam LES channel395DFSEM (kEqn, vanDriest, Euler),
#                 the channel cut to 2 m and 8 cells long, 6 steps: inlet
#                 turbulentDFSEMInlet with R, L and U from
#                 constant/boundaryData (nearestCell); restart from
#                 OpenFOAM's 0.012 (eddies seeded afresh, as v1912)
#   inlineDFSEM   the same mesh, laminar, backward, 10 steps: R, L and U given in
#                 the condition (R with off-diagonal stresses), d 2,
#                 nCellPerEddy 2
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. Must-fail control: a
# changed condition parameter in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/turbulent_inflow_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: turbulent_inflow_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/LES/channel395DFSEM" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# Every solver to 1e-14: PCG for p, PBiCGStab for the transport equations.
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
        foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        if [[ $k =~ ^\"?\(?p ]]; then
            for g in nPreSweeps nPostSweeps cacheAgglomeration nCellsInCoarsestLevel agglomerator mergeLevels; do
                foamDictionary -entry "solvers/$k/$g" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
            done
            fd -entry "solvers/$k/solver" -set PCG "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DIC "$1/system/fvSolution"
        else
            fd -entry "solvers/$k/solver" -set PBiCGStab "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DILU "$1/system/fvSolution"
        fi
    done
}
# channel <dir> <endTime> <writeInterval(steps)>: the tutorial, 2 m long.
channel() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395DFSEM" "$c"
    rm -f "$c/Allrun" "$c/README" "$c/system/decomposeParDict"
    sed -i -E 's/^L +#eval\{ 20\*pi\(\) \};/L   2;/; s/\(500 23 82\)/(8 23 16)/g' "$c/system/blockMeshDict"
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    foamDictionary -entry timeStart -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry purgeWrite -set 0 "$c/system/controlDict"
    # limitedLinear flips on round-off in the uniform initial k: upwind.
    sed -i -E 's/Gauss limitedLinear 0.1;/Gauss upwind;/' "$c/system/fvSchemes"
    tight "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
}

declare -A appOf endOf fieldsOf controlOf restartOf
cases=()

# --- channelDFSEM --------------------------------------------------------------
c="$WORK/channelDFSEM"
channel "$c" 0.024 3
# Euler: a v1912 restart with backward takes its old-old time from the
# written uniform/time and U_0, which VelaCFD's pimpleFoam does not read.
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
cases+=(channelDFSEM)
appOf[channelDFSEM]=pimpleFoam
endOf[channelDFSEM]=0.024
fieldsOf[channelDFSEM]="U p k nut"
restartOf[channelDFSEM]=0.012
controlOf[channelDFSEM]="0/U boundaryField/inlet/d 1.05"

# --- inlineDFSEM ---------------------------------------------------------------
c="$WORK/inlineDFSEM"
channel "$c" 0.04 10
fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
rm -rf "$c/constant/boundaryData"
cat > "$c/inlet.txt" <<'EOF'
{
    type            turbulentDFSEMInlet;
    delta           2;
    d               2;
    nCellPerEddy    2;
    R               uniform (1 0.1 0.05 0.5 0.02 0.4);
    L               uniform 0.1;
    U               uniform (10 0 0);
    value           uniform (10 0 0);
}
EOF
fd -entry boundaryField/inlet -set "$(cat "$c/inlet.txt")" "$c/0/U"
cases+=(inlineDFSEM)
appOf[inlineDFSEM]=pimpleFoam
endOf[inlineDFSEM]=0.04
fieldsOf[inlineDFSEM]="U p"
controlOf[inlineDFSEM]="0/U boundaryField/inlet/R uniform (1 0.1001 0.05 0.5 0.02 0.4)"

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
    grep -h "seeded" "$c/log.$app" "$v/log.vela" | sed 's/^/  /'
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 ${fieldsOf[$name]} || fail=1
    if [ -n "${restartOf[$name]:-}" ]; then
        # Restart from OpenFOAM's written state, compared with an OpenFOAM
        # restart (both seed new eddies).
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
