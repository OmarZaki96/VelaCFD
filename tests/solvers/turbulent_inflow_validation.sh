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
#   channelDFM    the channel as one block (8 x 46 x 16, the tutorial's
#                 wall grading), LES, Euler, 6 steps: inlet
#                 turbulentDigitalFilterInlet (digitalFilter, Gaussian
#                 filters) with R and UMean from the channel395DFSEM
#                 boundaryData; restart from OpenFOAM's 0.012
#   inlineFSM     the same mesh, laminar, Euler, 6 steps:
#                 reducedDigitalFilter with uniform R and UMean,
#                 isContinuous (the restart from 0.012 reads the written
#                 random-number boxes). v1912's forward-stepwise blend
#                 assigns to a temporary and changes nothing; VelaCFD
#                 does the same
#
#   pisoTurbulentInlet  pisoFoam LES pitzDaily (dynamicKEqn), 10 steps,
#                 turbulentInlet on U; restart from OpenFOAM's 5e-5
#   rhoTurbulentInlet  rhoPimpleFoam LES pitzDaily (kEqn), 10 steps,
#                 turbulentInlet on U (alpha 0.3) and on T (scalar); restart
#
# The one-block mesh keeps v1912's digital filter on its grid: it locates
# face i by patch point i, and with the tutorial's two-block inlet some of
# those points lie on the far edge, where v1912 reads past its random
# numbers (undefined; it aborts here).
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

# oneBlock <dir>: the channel's two blocks merged into one (same grading).
oneBlock() {
    python3 - "$1/system/blockMeshDict" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i, j = s.index('blocks'), s.index('edges')
s = s[:i] + """blocks
(
    hex ( 0  1  3  4  6  7  9 10) (8 46 16) simpleGrading (1 ((0.5 0.5 25)(0.5 0.5 0.04)) 1)
);

""" + s[j:]
for a, b in (('((1 2 5 0)(2 3 4 5))', '((1 3 4 0))'), ('((6 11 8 7)(11 10 9 8))', '((6 10 9 7))'),
             ('((0 5 11 6)(5 4 10 11))', '((0 4 10 6))'), ('((1 7 8 2)(2 8 9 3))', '((1 7 9 3))')):
    assert a in s
    s = s.replace(a, b)
open(p, 'w').write(s)
PY
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

# --- channelDFM ----------------------------------------------------------------
c="$WORK/channelDFM"
channel "$c" 0.024 3
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
oneBlock "$c"
# The channel395DFSEM profiles (R, and U as UMean).
cp "$c/constant/boundaryData/inlet/0/U" "$c/constant/boundaryData/inlet/0/UMean"
cat > "$c/inlet.txt" <<'EOF'
{
    type                turbulentDigitalFilterInlet;
    variant             digitalFilter;
    planeDivisions      ( 20 12 );
    L                   ( 0.78035508 0.31085352 0.342261 0.1728125 0.171875
                          0.22459375 0.172787596 0.171889998 0.224578995 );
    patchNormalSpeed    20.133;
    value               uniform (17.55 0 0);
}
EOF
fd -entry boundaryField/inlet -set "$(cat "$c/inlet.txt")" "$c/0/U"
cases+=(channelDFM)
appOf[channelDFM]=pimpleFoam
endOf[channelDFM]=0.024
fieldsOf[channelDFM]="U p k nut"
restartOf[channelDFM]=0.012
controlOf[channelDFM]="0/U boundaryField/inlet/modelConst -1.57"

# --- inlineFSM -----------------------------------------------------------------
c="$WORK/inlineFSM"
channel "$c" 0.024 3
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
oneBlock "$c"
rm -rf "$c/constant/boundaryData"
cat > "$c/inlet.txt" <<'EOF'
{
    type                turbulentDigitalFilterInlet;
    variant             reducedDigitalFilter;
    planeDivisions      ( 10 24 );
    L                   ( 0.5 0.3 0.3 0.2 0.2 0.25 0.2 0.2 0.25 );
    patchNormalSpeed    12;
    R                   uniform (2 0.3 0.1 1 0.05 0.8);
    UMean               uniform (12 0 0);
    isContinuous        true;
    value               uniform (12 0 0);
}
EOF
fd -entry boundaryField/inlet -set "$(cat "$c/inlet.txt")" "$c/0/U"
cases+=(inlineFSM)
appOf[inlineFSM]=pimpleFoam
endOf[inlineFSM]=0.024
fieldsOf[inlineFSM]="U p"
restartOf[inlineFSM]=0.012
controlOf[inlineFSM]="0/U boundaryField/inlet/planeDivisions (10 25)"

# --- turbulentInlet (random relaxation towards a reference value) -------------
# pitzDaily <src> <dir>: an LES pitzDaily tutorial, 10 steps of 1e-5 s,
# written every 5 steps, tight solvers, upwind k (limitedLinear flips on
# round-off).
pitzDaily() {
    rm -rf "${2:?}"
    cp -r "$TUT/$1" "$2"
    chmod -R u+w "$2"
    for e in "endTime 1e-4" "deltaT 1e-5" "writeControl timeStep" "writeInterval 5" "writePrecision 17" \
             "writeFormat ascii" "adjustTimeStep no" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$2/system/controlDict"
    done
    foamDictionary -entry functions -remove "$2/system/controlDict" >/dev/null 2>&1 || true
    tight "$2"
    for k in 'div(phi,k)' 'div(phi,B)' 'div(phi,muTilda)'; do
        foamDictionary -entry "divSchemes/$k" "$2/system/fvSchemes" >/dev/null 2>&1 &&
            fd -entry "divSchemes/$k" -set 'Gauss upwind' "$2/system/fvSchemes"
    done
    (cd "$2" && blockMesh > log.blockMesh 2>&1) || { echo "$2: blockMesh failed"; exit 1; }
}
# pisoFoam, dynamicKEqn: its filter(U) evaluates U's conditions while the
# model is set up, so v1912 draws once at the start time as well.
c="$WORK/pisoTurbulentInlet"
pitzDaily incompressible/pisoFoam/LES/pitzDaily "$c"
cases+=(pisoTurbulentInlet)
appOf[pisoTurbulentInlet]=pisoFoam
endOf[pisoTurbulentInlet]=0.0001
fieldsOf[pisoTurbulentInlet]="U p k nut"
restartOf[pisoTurbulentInlet]=5e-05
controlOf[pisoTurbulentInlet]="0/U boundaryField/inlet/fluctuationScale (0.02002 0.01 0.01)"
# rhoPimpleFoam, kEqn: alpha 0.3 on U and a scalar turbulentInlet on T.
c="$WORK/rhoTurbulentInlet"
pitzDaily compressible/rhoPimpleFoam/LES/pitzDaily "$c"
fd -entry boundaryField/inlet/alpha -set 0.3 "$c/0/U"
fd -entry boundaryField/inlet -set '{ type turbulentInlet; referenceField uniform 300; fluctuationScale 0.02; value uniform 300; }' "$c/0/T"
cases+=(rhoTurbulentInlet)
appOf[rhoTurbulentInlet]=rhoPimpleFoam
endOf[rhoTurbulentInlet]=0.0001
fieldsOf[rhoTurbulentInlet]="U p T k nut"
restartOf[rhoTurbulentInlet]=5e-05
controlOf[rhoTurbulentInlet]="0/U boundaryField/inlet/alpha 0.3003"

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
    grep -h "seeded" "$c/log.$app" "$v/log.vela" | sed 's/^/  /'  || true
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
