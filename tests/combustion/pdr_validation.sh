#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of PDRFoam: VelaCFD (the `vela` command) against a real
# OpenFOAM installation, on the PDRFoam tutorial flamePropagationWithObstacles
# (8025 cells, prepared by OpenFOAM's blockMesh, changeDictionary, topoSet and
# PDRMesh -overwrite: porosity/distributed-resistance obstacle fields, an
# ignited propane cloud, PDRkEpsilon, basic drag, the transport Xi model
# with the SCOPE flame speed, and a baffle that opens under pressure,
# activePressureForceBaffleVelocity on a wall + cyclic pair):
#   - flamePropagation: the tutorial for 4 ms (30 steps; the baffle
#     stays shut, its pressure difference stays under 8000 Pa);
#   - baffleOpening: the baffle threshold lowered to 3000 Pa, so it opens
#     during the run and the cyclic and wall face areas change every step;
#   - baffleRestart: restarted from baffleOpening's OpenFOAM output (the
#     baffle's open fraction is read back from U) to 4 ms, with the mesh and
#     the obstacle fields in 0, where PDRMesh writes them.
# PDRMesh writes the mesh into the start time; for the other runs the gate moves
# it to constant/polyMesh and copies the obstacle fields next to it, where both
# codes read them. The cases solve to 1e-14 (p, rho) and 1e-17 (the
# transported scalars, relTol 0): at the tutorial's looser tolerances the
# two codes' different solver paths (one more iteration or one less) leave
# 1e-9 differences in k where nut is large. The scalars are upwind (b, Xi,
# k, epsilon and the multivariate selection): their initial fields are
# uniform, so a limiter would be decided by round-off. Fields, the number of
# time steps and every "Open fraction" log line are compared. VelaCFD runs
# with -strict.
#
# Also the PDRFoam pipeLattice tutorial (33.6k cells), prepared as its
# Allrun does (PDRblockMesh, PDRsetFields, topoSet, refineHexMesh around the
# ignition point, setFields), 8 steps of 5 us through ignition at 20 us:
# Gauss pointLinear grad(b), and the PIMPLE residualControl that ends the
# outer loop (converged in 2 of 10 iterations). Tight PCG/PBiCGStab solvers;
# the multicomponent thermo's unread liquids/solids/steam/inertSpecie
# entries (v1912's inhomogeneousMixture reads none) are removed. The flow
# before ignition is round-off (|U| ~ 1e-11), whose fluxes flip sign
# between the codes: phi matches to ~1e-6 of its maximum, the rest to
# 1e-8 or better.
#
# Must-fail controls: each comparison is repeated with the molecular weight
# of the oxidant changed by 0.1% in the VelaCFD copy, and must FAIL.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pdr_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v PDRFoam >/dev/null || { echo "OpenFOAM is not sourced (PDRFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/PDRFoam/flamePropagationWithObstacles" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/PDRFoam/flamePropagationWithObstacles"
echo "== OpenFOAM: $(command -v PDRFoam), tutorial: $TUT, work dir: $WORK"

OBSTACLES="Aw B CR CT Lobs Nv betav nsv"
fd() { foamDictionary "$@" >/dev/null; }
prep() {  # dst: the tutorial's mesh and fields, as its Allrun makes them
    rm -rf "$1"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/0"
    cp -r "$1/0.orig" "$1/0"
    local u
    for u in blockMesh changeDictionary topoSet; do
        (cd "$1" && "$u" > "log.$u" 2>&1) || { echo "$1: $u failed"; exit 1; }
    done
    (cd "$1" && PDRMesh -overwrite > log.PDRMesh 2>&1) || { echo "$1: PDRMesh failed"; exit 1; }
    [ -d "$1/0/polyMesh" ] || { echo "$1: PDRMesh did not write 0/polyMesh"; exit 1; }
    rm -rf "$1/constant/polyMesh"
    mv "$1/0/polyMesh" "$1/constant/polyMesh"
    local f
    for f in $OBSTACLES; do cp "$1/0/$f" "$1/constant/$f"; done
    fd -entry endTime -set 0.004 "$1/system/controlDict"
    fd -entry writeControl -set timeStep "$1/system/controlDict"
    fd -entry writeInterval -set 10 "$1/system/controlDict"
    fd -entry writePrecision -set 17 "$1/system/controlDict"
    fd -entry timePrecision -set 12 "$1/system/controlDict"
    fd -entry writeFormat -set ascii "$1/system/controlDict"
    # The multivariate selection's entries (inside a stream, so sed, before
    # foamDictionary rewrites the file on one line).
    sed -i -E 's/^( +)(ft|b|Xi|ha|hau)( +)limitedLinear(01)? 1;/\1\2\3upwind;/' "$1/system/fvSchemes"
    [ "$(grep -cE '^ +(ft|b|Xi|ha|hau) +upwind;' "$1/system/fvSchemes")" = 5 ] ||
        { echo "$1: could not make the multivariate selection upwind"; exit 1; }
    local k
    for k in 'div(phi,k)' 'div(phi,epsilon)' 'div(phiXi,Xi)' 'div(phiSt,b)'; do
        fd -entry "divSchemes/$k" -set 'Gauss upwind' "$1/system/fvSchemes"
    done
    for k in rho rhoFinal p pFinal '"(b|Xi|ft|ha|hau|k|epsilon)"' '"(b|Xi|ft|ha|hau|k|epsilon)Final"'; do
        fd -entry "solvers/$k" -remove "$1/system/fvSolution"
    done
    fd -entry 'solvers/"(p|rho)(|Final)"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
        "$1/system/fvSolution"
    fd -entry 'solvers/"(b|Xi|ft|ha|hau|k|epsilon)(|Final)"' \
        -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-17; relTol 0; maxIter 5000; }' "$1/system/fvSolution"
}
# Molecular weight of the oxidant *= factor.
perturbW() {  # case factor
    python3 - "$1/constant/thermophysicalProperties" "$2" <<'PY'
import re, sys
p, f = sys.argv[1], float(sys.argv[2])
s = open(p).read()
o = s.index("oxidant")
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, o)
old = float(m.group(2))
open(p, "w").write(s[: m.start(2)] + repr(old * f) + s[m.end(2):])
print(f"  control: oxidant molWeight {old!r} -> {old * f!r}")
PY
}
# Time directories of a case, sorted by value (0 included).
times() { (cd "$1" && ls -d [0-9]* 2>/dev/null | grep -E '^[-+0-9.e]+$' | sort -g); }
# The same number of written times, and every "Open fraction" line of the
# logs within tol (relative).
compareRun() {  # vela-case vela-log of-case of-log tol [no-baffle]
    python3 - "$2" "$4" "$5" "$(times "$1" | wc -l)" "$(times "$3" | wc -l)" "${6:-0}" <<'PY'
import re, sys
def fractions(p):
    return [float(x) for x in re.findall(r"^Open fraction = (\S+)$", open(p).read(), re.M)]
def steps(p):
    return len(re.findall(r"^Time = ", open(p).read(), re.M))
a, b, tol = fractions(sys.argv[1]), fractions(sys.argv[2]), float(sys.argv[3])
d = max((abs(x - y) / max(abs(y), 1e-300) for x, y in zip(a, b)), default=0.0)
bad = len(a) != len(b) or (not a and sys.argv[6] != "1") or d > tol or sys.argv[4] != sys.argv[5] or steps(sys.argv[1]) != steps(sys.argv[2])
print(f"  time steps: {steps(sys.argv[1])} vs {steps(sys.argv[2])}, written times: {sys.argv[4]} vs {sys.argv[5]}; "
      f"open fraction: {len(a)} vs {len(b)} lines, last {a[-1] if a else '-'} vs {b[-1] if b else '-'}, "
      f"max rel diff = {d:.3e}" + ("  FAILED" if bad else ""))
sys.exit(1 if bad else 0)
PY
}

FIELDS="U p T Tu b Xi Su St ft k epsilon nut alphat phi rho"
cases=()
declare -A tolerance=() restartFrom=() noBaffle=()

prep "$WORK/flamePropagation"
cases+=(flamePropagation)
tolerance[flamePropagation]=1e-10

c="$WORK/baffleOpening"
rm -rf "$c"
cp -r "$WORK/flamePropagation" "$c"
fd -entry boundaryField/baffleWall/minThresholdValue -set 3000 "$c/0/U"
cases+=(baffleOpening)
tolerance[baffleOpening]=1e-10

# Filled from baffleOpening's first OpenFOAM output below.
cases+=(baffleRestart)
tolerance[baffleRestart]=1e-10
restartFrom[baffleRestart]=baffleOpening

# pipeLattice, as its Allrun prepares it (refine 0: PDRblockMesh, topoSet,
# PDRsetFields only, as preProcessing/PDRsetFields tutorials do).
pdrTutorial() {  # name tutorial-dir endTime refine(0|1)
    local c="$WORK/$1" k u
    rm -rf "$c"
    cp -r "$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    cp -r "$c/0.orig" "$c/0"
    (cd "$c" && PDRblockMesh > log.PDRblockMesh 2>&1) || { echo "$1: PDRblockMesh failed"; exit 1; }
    if [ "$4" = 1 ]; then
        (cd "$c" && PDRsetFields > log.PDRsetFields 2>&1) || { echo "$1: PDRsetFields failed"; exit 1; }
        {
            echo "// Ignition point extracted from constant/combustionProperties"
            foamDictionary -entry ignitionSites "$c/constant/combustionProperties" |
                sed -ne 's/^.*\(location *([^;]*\).*$/\1;/p'
        } > "$c/constant/ignitionPoint"
        (cd "$c" && topoSet > log.topoSet 2>&1 && refineHexMesh ignition > log.refineHexMesh 2>&1 &&
            setFields > log.setFields 2>&1) || { echo "$1: topoSet/refineHexMesh/setFields failed"; exit 1; }
    else
        (cd "$c" && topoSet > log.topoSet 2>&1 && PDRsetFields > log.PDRsetFields 2>&1) ||
            { echo "$1: topoSet/PDRsetFields failed"; exit 1; }
    fi
    foamDictionary -entry startFrom -value "$c/system/controlDict" | grep -qx latestTime ||
        { echo "$1: startFrom latestTime expected"; exit 1; }
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    for k in inertSpecie liquids solids steam; do fd -entry "$k" -remove "$c/constant/thermophysicalProperties"; done
    grep -q "Gauss pointLinear" "$c/system/fvSchemes" || { echo "$1: grad(b) Gauss pointLinear expected"; exit 1; }
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k" -remove "$c/system/fvSolution"
    done
    fd -entry 'solvers/"(p|rho)(|Final)"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry 'solvers/"(b|Xi|Xp|Ep|GRxp|GRep|ft|h|hu|ha|hau|k|epsilon)(|Final)"' \
        -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
    cases+=("$1")
    tolerance[$1]=1e-5
    noBaffle[$1]=1
}
pdrTutorial pipeLattice "$TUT/../pipeLattice" 4.5e-05 1

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    if [ -n "${restartFrom[$name]:-}" ]; then
        src="$WORK/${restartFrom[$name]}"
        s=$(times "$src" | sed -n 2p)
        [ -n "$s" ] || { echo "$name: needs ${restartFrom[$name]}'s OpenFOAM output (run it too)"; exit 1; }
        rm -rf "$c" && mkdir -p "$c"
        cp -r "$src/constant" "$src/system" "$src/fuels" "$src/$s" "$c/"
        # The mesh and the obstacle fields where PDRMesh writes them, in 0:
        # both codes must find them there from a later start time.
        mkdir "$c/0"
        mv "$c/constant/polyMesh" "$c/0/"
        for f in $OBSTACLES; do mv "$c/constant/$f" "$c/0/"; done
        fd -entry startTime -set "$s" "$c/system/controlDict"
        grep -q "openFraction *0;" "$c/$s/U" && { echo "$name: the baffle had not opened at $s"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && PDRFoam > log.PDRFoam 2>&1) || { echo "$name: PDRFoam failed"; tail "$c/log.PDRFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (PDRFoam)" "$v/log.vela" || { echo "$name: vela did not run PDRFoam"; fail=1; }
    # Adaptive time steps: the last time directories are compared (their
    # names can differ in the last digit).
    tv=$(times "$v" | tail -1)
    tc=$(times "$c" | tail -1)
    echo "== $name (t = $tc)"
    tol=${tolerance[$name]}
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$tv" "$c/$tc" "$tol" $FIELDS || fail=1
    compareRun "$v" "$v/log.vela" "$c" "$c/log.PDRFoam" "$tol" "${noBaffle[$name]:-0}" || fail=1
    perturbW "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    tk=$(times "${v}_control" | tail -1)
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$tk" "$c/$tc" "$tol" $FIELDS > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all PDRFoam gates passed"
