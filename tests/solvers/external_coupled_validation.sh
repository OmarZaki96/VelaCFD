#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# externalCoupled in a single-region solver (rhoPimpleFoam) with the
# externalCoupledTemperature and externalCoupled conditions, against
# OpenFOAM v1912. The case is the externalCoupledSquareBendLiq tutorial
# (kEpsilon), coarsened (1525 cells), with air (perfect gas, internal
# energy) for the tutorial's liquid water (VelaCFD has no liquidProperties
# thermo yet), run for 10 steps with upwind convection and every linear
# solver to 1e-14 (p to 1e-12, ~1e5 Pa).
# tests/cht/external_slave.py plays the external program in both runs
# (initByExternal; it answers each exchange with the reported temperature
# + 10, gradient -50 and value fraction 0.5):
#
#   sqBendTemperature  the tutorial: inletWalls externalCoupledTemperature
#                      (outputTemperature wall)
#   sqBendFluid        outputTemperature fluid, htcRefTemperature user
#                      (Tref 300), calcFrequency 2
#   sqBendMixed        inletWalls the generic externalCoupled condition
#   sqBendWriteNow     sqBendTemperature to t = 0.04; the 5th answer's lock
#                      file reads action=writeNow: v1912 runs one more step,
#                      writes it (t = 0.012) and stops
#   sqBendNextWrite    the 3rd answer asks for nextWrite: stops at t = 0.02
#
# The time directories written must be the same.
# Compared: the fields at the last time (1e-8 of the reference's spread),
# every exchanged <field>.out file (header lines identical, values to
# 1e-8 relative: area, temperature, heat flux and heat transfer
# coefficient) and the patch geometry files (identical).
# Must-fail control: the inlet mass flow rate scaled by 1.001 in the VelaCFD
# copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/external_coupled_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: external_coupled_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
SLAVE="$HERE/../cht/external_slave.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/externalCoupledSquareBendLiq" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts on any `functions` entry
# (dictionary::digest()); OpenFOAM runs with a small LD_PRELOAD shim, as in
# tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fd() { foamDictionary "$@" >/dev/null; }
hdr='FoamFile { version 2.0; format ascii;'

cases=()
declare -A tOf=() slaveOf=() stopOf=()
# bend <case> <inletWalls T condition> [externalCoupled entries]
bend() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$TUT/compressible/rhoPimpleFoam/RAS/externalCoupledSquareBendLiq" "$c"
    chmod -R u+w "$c"
    rm -rf "${c:?}/0"
    cp -r "$c/0.orig" "$c/0"
    sed -i -e 's/inlet  ( 20 20 20)/inlet  (5 5 5)/' -e 's/outlet (200 20 20)/outlet (40 5 5)/' \
        -e 's/bend1  ( 30 20 20)/bend1  (8 5 5)/' -e 's/bend2  ( 30 20 20)/bend2  (8 5 5)/' "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cat > "$c/constant/thermophysicalProperties" <<EOF
$hdr class dictionary; object thermophysicalProperties; }
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    fd -entry boundaryField.inlet.rhoInlet -set 1.16 "$c/0/U"
    # changeDictionary's coupleGroup (the tutorial's Allrun.pre).
    python3 - "$c/0/T" "$2" <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r"(\n\s*inletWalls\s*\n\s*)\{[^}]*\}", lambda m: m.group(1) + "{ " + sys.argv[2] + " }", s)
assert n == 1
open(p, "w").write(s)
PYEOF
    python3 - "$c/constant/polyMesh/boundary" <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r"(\n\s*inletWalls\s*\n\s*\{[^}]*?)inGroups[^;]*;", r"\1inGroups        List<word> 2(coupleGroup wall);", s)
assert n == 1
open(p, "w").write(s)
PYEOF
    grep -q coupleGroup "$c/constant/polyMesh/boundary" || { echo "$1: coupleGroup not set"; exit 1; }
    cat > "$c/system/externalCoupled" <<EOF
externalCoupled
{
    type            externalCoupled;
    libs            (fieldFunctionObjects);
    log             true;
    executeControl  timeStep;
    commsDir        "<case>/comms";
    waitInterval    1;
    timeOut         300;
    initByExternal  true;
    ${3:-}
    regions { ".*" { coupleGroup { writeFields (T); readFields (T); } } }
}
EOF
    python3 - "$c/system/controlDict" <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("functions")
s = s[:i] + 'functions\n{\n    #include "externalCoupled"\n}\n'
open(p, "w").write(s)
PYEOF
    fd -entry endTime -set 0.02 "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    fd -entry timePrecision -set 6 "$c/system/controlDict"
    fd -entry runTimeModifiable -set false "$c/system/controlDict"
    sed -i -E 's/Gauss linearUpwind limited;/Gauss upwind;/' "$c/system/fvSchemes"
    cat > "$c/system/fvSolution" <<EOF
$hdr class dictionary; object fvSolution; }
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|e|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nCorrectors 3; nNonOrthogonalCorrectors 0; pMinFactor 0.1; pMaxFactor 1.5; transonic no; consistent no; }
relaxationFactors { equations { ".*" 1; } }
EOF
    cases+=("$1")
    tOf[$1]=0.02
}
bend sqBendTemperature "type externalCoupledTemperature; outputTemperature wall; value uniform 250;"
slaveOf[sqBendTemperature]=externalCoupledTemperature
bend sqBendFluid "type externalCoupledTemperature; outputTemperature fluid; htcRefTemperature user; Tref 300; value uniform 250;" "calcFrequency 2;"
slaveOf[sqBendFluid]=externalCoupledTemperature
bend sqBendMixed "type externalCoupled; refValue uniform 250; refGradient uniform 0; valueFraction uniform 1; value uniform 250;"
slaveOf[sqBendMixed]=externalCoupled
for x in WriteNow:5:writeNow:0.012 NextWrite:3:nextWrite:0.02; do
    IFS=: read -r n k a t <<<"$x"
    bend "sqBend$n" "type externalCoupledTemperature; outputTemperature wall; value uniform 250;"
    fd -entry endTime -set 0.04 "$WORK/sqBend$n/system/controlDict"
    slaveOf[sqBend$n]=externalCoupledTemperature
    stopOf[sqBend$n]="$k:$a"
    tOf[sqBend$n]=$t
done

# run <case-dir> <log> <command...>: the solver in the background while the
# external program answers.
run() {
    local d=$1 lg=$2 name n pid
    shift 2
    name=$(basename "$d")
    name=${name%_control}
    name=${name%_vela}
    n=$(python3 - "$d" <<'PYEOF'
import re, sys
t = open(sys.argv[1] + "/constant/polyMesh/boundary").read()
print(re.search(r"\n\s*inletWalls\s*\n\s*\{[^}]*?nFaces\s+(\d+)", t).group(1))
PYEOF
)
    rm -rf "$d/comms"
    # shellcheck disable=SC2086 # the optional stop request
    python3 "$SLAVE" "$d" T coupleGroup "$n:${slaveOf[$name]}" 300 ${stopOf[$name]:-} > "$d/log.slave" 2>&1 &
    pid=$!
    if ! (cd "$d" && "$@" > "$lg" 2>&1); then
        kill "$pid" 2>/dev/null || true
        wait "$pid" 2>/dev/null || true
        return 1
    fi
    wait "$pid" || { echo "$name: external program failed"; tail "$d/log.slave"; return 1; }
}
# exchanged <vela-case> <openfoam-case>: .out files and the geometry.
exchanged() {
    python3 - "$1/comms" "$2/comms" <<'PYEOF'
import os, sys
a, b = sys.argv[1], sys.argv[2]
fa, fb = sorted(os.listdir(a + "/archive")), sorted(os.listdir(b + "/archive"))
if fa != fb or not fb:
    sys.exit(f"  exchanged files differ: {fa} vs {fb}")
worst = 0.0
for f in fb:
    la = open(os.path.join(a, "archive", f)).read().splitlines()
    lb = open(os.path.join(b, "archive", f)).read().splitlines()
    ha = [l for l in la if l.startswith("#")]
    hb = [l for l in lb if l.startswith("#")]
    if ha != hb:
        sys.exit(f"  {f}: header {ha} vs {hb}")
    x = [[float(v) for v in l.split()] for l in la if l.strip() and not l.startswith("#")]
    y = [[float(v) for v in l.split()] for l in lb if l.strip() and not l.startswith("#")]
    if [len(r) for r in x] != [len(r) for r in y]:
        sys.exit(f"  {f}: shapes differ")
    for j in range(len(y[0])):
        scale = max(abs(r[j]) for r in y) or 1.0
        worst = max([worst] + [abs(p[j] - q[j]) / scale for p, q in zip(x, y)])
print(f"  exchanged files ({len(fb)}): max rel diff per column {worst:.2e}")
bad = worst > 1e-8
for g in ("patchPoints", "patchFaces"):
    same = open(f"{a}/coupleGroup/{g}").read() == open(f"{b}/coupleGroup/{g}").read()
    print(f"  coupleGroup/{g}: {'identical' if same else 'differs'}")
    bad = bad or not same
sys.exit(1 if bad else 0)
PYEOF
}

fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    t=${tOf[$name]}
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    run "$c" log.rhoPimpleFoam env LD_PRELOAD="$PRELOAD" rhoPimpleFoam ||
        { echo "$name: rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
    run "$v" log.vela "$BUILD/vela" -strict -case . || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name (rhoPimpleFoam, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 T U p k epsilon nut alphat || fail=1
    exchanged "$v" "$c" || fail=1
    a=$(cd "$v" && ls -d 0.[0-9]* 2>/dev/null | sort -g | tr '\n' ' ')
    b=$(cd "$c" && ls -d 0.[0-9]* 2>/dev/null | sort -g | tr '\n' ' ')
    if [ "$a" = "$b" ]; then echo "  time directories: identical ($b)"; else echo "  time directories: $a vs $b"; fail=1; fi
    fd -entry boundaryField.inlet.massFlowRate -set "constant 0.01001" "${v}_control/0/U"
    run "${v}_control" log.vela "$BUILD/vela" -strict -case . || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 T U p k epsilon nut alphat > "${v}_control/compare.txt" 2>&1; then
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
