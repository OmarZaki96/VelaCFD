#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# timeVaryingMappedFixedValue against OpenFOAM v1912: inlet values read from
# constant/boundaryData and mapped from its sample points to the faces.
#
#   exptInlet     simpleFoam pitzDailyExptInlet (U, k and epsilon measured
#                 on two rows of sample points, planarInterpolation), 6
#                 iterations; restart from OpenFOAM's iteration 3
#   pimpleMapped  the same case run by pimpleFoam (Euler, 1e-5 s steps, to
#                 8e-5 s) with samples at 0, 2e-5 and 5e-5 s (held after the
#                 last): U with setAverage (the averages after the sample
#                 lists) and an offset table, k mapped with mapMethod
#                 nearest, epsilon planar with a constant offset; restart
#                 from OpenFOAM's 4e-5 s, between two sample times
#
# planarInterpolation perturbs the sample points by 1e-5 of their bounding
# box with v1912's random stream before triangulating them, which decides the
# diagonals of the measured grid's rectangles: the values agree to
# round-off only if VelaCFD draws the same jitter and builds the same
# Delaunay triangulation.
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. Must-fail controls: the
# jitter changed (perturb 2e-5) for exptInlet; one sample average changed
# by 0.1% for pimpleMapped.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/mapped_inlet_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mapped_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDailyExptInlet" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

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
# expt <dir>: the tutorial with tight solvers, no function objects.
expt() {
    rm -rf "${1:?}"
    cp -r "$TUT/incompressible/simpleFoam/pitzDailyExptInlet" "$1"
    chmod -R u+w "$1"
    rm -f "$1/Allrun" "$1/Allclean"
    foamDictionary -entry functions -remove "$1/system/controlDict" >/dev/null 2>&1 || true
    for e in "writeControl timeStep" "writePrecision 17" "writeFormat ascii" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$1/system/controlDict"
    done
    foamDictionary -entry SIMPLE/residualControl -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
    tight "$1"
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
}

declare -A appOf endOf fieldsOf controlOf restartOf
cases=()

# --- exptInlet ------------------------------------------------------------------
c="$WORK/exptInlet"
expt "$c"
fd -entry endTime -set 6 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
cases+=(exptInlet)
appOf[exptInlet]=simpleFoam
endOf[exptInlet]=6
fieldsOf[exptInlet]="U p k epsilon nut"
restartOf[exptInlet]=3
controlOf[exptInlet]='fd -entry boundaryField/inlet/perturb -set 2e-5 "$d/0/U"'

# --- pimpleMapped -----------------------------------------------------------------
c="$WORK/pimpleMapped"
expt "$c"
for e in "application pimpleFoam" "endTime 8e-5" "deltaT 1e-5" "writeInterval 2"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fd -entry PIMPLE -set '{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }' "$c/system/fvSolution"
foamDictionary -entry SIMPLE -remove "$c/system/fvSolution" >/dev/null
foamDictionary -entry relaxationFactors -remove "$c/system/fvSolution" >/dev/null
fd -entry solvers/pFinal -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon)Final"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
# Samples at 2e-5 and 5e-5: the measured profiles scaled; U's lists end
# with the wanted average.
python3 - "$c/constant/boundaryData/inlet" <<'PY'
import os, re, sys
d = sys.argv[1]
def scaled(text, f):
    return re.sub(r'-?\d+\.?\d*(?:[eE][-+]?\d+)?', lambda m: repr(float(m.group()) * f), text)
averages = {'0': '(10 0 0)', '2e-05': '(12 0 0)', '5e-05': '(9 0 0)'}
for t, f in (('2e-05', 1.2), ('5e-05', 0.9)):
    os.makedirs(os.path.join(d, t), exist_ok=True)
    for field, g in (('U', 1.0), ('k', 1.1), ('epsilon', 1.3)):
        s = open(os.path.join(d, '0', field)).read()
        i, j = s.index('('), s.rindex(')') + 1
        open(os.path.join(d, t, field), 'w').write(s[:i] + scaled(s[i:j], f * g) + '\n')
for t, avg in averages.items():
    p = os.path.join(d, t, 'U')
    s = open(p).read()
    s = s[:s.rindex(')') + 1] + '\n' + avg + '\n'
    open(p, 'w').write(s)
PY
fd -entry boundaryField/inlet/setAverage -set true "$c/0/U"
fd -entry boundaryField/inlet/offset -set 'table ((0 (0 0 0)) (1e-4 (0.5 0.1 0)))' "$c/0/U"
fd -entry boundaryField/inlet/mapMethod -set nearest "$c/0/k"
fd -entry boundaryField/inlet/offset -set 0.01 "$c/0/epsilon"
cases+=(pimpleMapped)
appOf[pimpleMapped]=pimpleFoam
endOf[pimpleMapped]=8e-05
fieldsOf[pimpleMapped]="U p k epsilon nut"
restartOf[pimpleMapped]=4e-05
controlOf[pimpleMapped]='sed -i "s/^(12 0 0)$/(12.012 0 0)/" "$d/constant/boundaryData/inlet/2e-05/U"'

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
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail -60 "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 ${fieldsOf[$name]} || fail=1
    if [ -n "${restartOf[$name]:-}" ]; then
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
    d="${v}_control"
    eval "${controlOf[$name]}"
    vela "$d" "$d/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "$d/$t" "$c/$t" 1e-8 ${fieldsOf[$name]} > "$d/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "$d/compare.txt"
        fail=1
    elif grep -q FAILED "$d/compare.txt"; then
        echo "  must-fail control: detected (as required)"
    else
        echo "  must-fail control: the comparison did not run"
        cat "$d/compare.txt"
        fail=1
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi
