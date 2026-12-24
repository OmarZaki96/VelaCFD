#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# externalCoupledTemperature with OpenFOAM v2412's time-varying user
# reference temperature: v2412 reads htcRefTemperature user's Tref as a
# Function1 of the time (v1912: a number), evaluated at the time output
# value when the patch data are written (the v2412
# externalCoupledSquareBendLiq tutorial switches it with an expression).
# The case is the coarsened square bend of external_coupled_validation.sh
# (v1912 tutorial copied at run time, air for the liquid, upwind, converged
# solvers) with a v2412 banner, outputTemperature fluid and
#   Tref { type expression; expression #{ arg() <= 0.01 ? 300 : 320 #}; }
# run for 10 steps (t = 0.02); tests/cht/external_slave.py answers each
# exchange with the reported temperature + 10, so the switch changes the
# flow. OpenFOAM v1912, which CI installs, cannot read the expression, so
# Vela is compared with what OpenFOAM v2412 computed for the same case,
# stored gzipped in tests/solvers/data/v2412ExternalCoupled: every
# exchanged T.out file (header identical, columns to 1e-8 relative) and the
# internal fields at t = 0.02 (1e-8 of their largest value). The lock file
# at the end reads the case's statusDone.
# Must-fail control: Tref 300 throughout (the reported fluid temperature
# never switches).
#
# MAKE_REFERENCE=1 rewrites the stored reference; it needs OF2412_RUN, a
# command that runs an OpenFOAM v2412 application in a case directory:
# "$OF2412_RUN <case dir> <application>".
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/solvers/v2412_external_coupled_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_external_coupled_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_external_coupled_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ExternalCoupled"
COMPARE="$HERE/compare_fields.py"
SLAVE="$HERE/../cht/external_slave.py"
FIELDS="T U p k epsilon"
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ "${MAKE_REFERENCE:-0}" = 1 ] && [ -z "${OF2412_RUN:-}" ]; then
    echo "v2412_external_coupled_validation.sh: MAKE_REFERENCE=1 needs OF2412_RUN" >&2
    exit 1
fi
TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/externalCoupledSquareBendLiq" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
hdr='FoamFile { version 2.0; format ascii;'

# bend <case dir> <Tref entry>
bend() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/compressible/rhoPimpleFoam/RAS/externalCoupledSquareBendLiq" "$c"
    chmod -R u+w "$c"
    rm -rf "${c:?}/0"
    cp -r "$c/0.orig" "$c/0"
    sed -i -e 's/inlet  ( 20 20 20)/inlet  (5 5 5)/' -e 's/outlet (200 20 20)/outlet (40 5 5)/' \
        -e 's/bend1  ( 30 20 20)/bend1  (8 5 5)/' -e 's/bend2  ( 30 20 20)/bend2  (8 5 5)/' "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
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
    python3 - "$c" "$2" <<'PYEOF'
import re, sys
c, tref = sys.argv[1], sys.argv[2]
p = c + "/0/U"
s = open(p).read()
s, n = re.subn(r"(\n\s*inlet\s*\n\s*\{[^}]*?rhoInlet\s+)[^;]+;", r"\g<1>1.16;", s)
assert n == 1
open(p, "w").write(s)
p = c + "/0/T"
s = open(p).read()
cond = ("type externalCoupledTemperature; outputTemperature fluid; htcRefTemperature user; "
        + tref + " value uniform 250;")
s, n = re.subn(r"(\n\s*inletWalls\s*\n\s*)\{[^}]*\}", lambda m: m.group(1) + "{ " + cond + " }", s)
assert n == 1
open(p, "w").write(s)
p = c + "/constant/polyMesh/boundary"
s = open(p).read()
s, n = re.subn(r"(\n\s*inletWalls\s*\n\s*\{[^}]*?)inGroups[^;]*;", r"\1inGroups        List<word> 2(coupleGroup wall);", s)
assert n == 1
open(p, "w").write(s)
p = c + "/system/controlDict"
s = open(p).read()
s = s[:s.index("functions")] + 'functions\n{\n    #include "externalCoupled"\n}\n'
for k, v in [("endTime", "0.02"), ("writeInterval", "10"), ("writePrecision", "15"), ("timePrecision", "6"),
             ("runTimeModifiable", "false")]:
    s, n = re.subn(r"^(" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, flags=re.M)
    assert n == 1, k
for f in ("/system/controlDict", "/0/T"):
    t = s if f == "/system/controlDict" else open(c + f).read()
    t = re.sub(r"Version:\s*v1912 ", "Version:  v2412 ", t, count=1)
    if f == "/system/controlDict":
        s = t
    else:
        open(c + f, "w").write(t)
open(p, "w").write(s)
p = c + "/system/fvSchemes"
s = open(p).read().replace("Gauss linearUpwind limited;", "Gauss upwind;")
open(p, "w").write(s)
PYEOF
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
    statusDone      done;
    regions { ".*" { coupleGroup { writeFields (T); readFields (T); } } }
}
EOF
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
    grep -q "v2412" "$c/system/controlDict" || { echo "the v2412 banner was not set"; exit 1; }
}

# run <case dir> <command...>: the solver in the background of the external program.
run() {
    local d=$1 n pid
    shift
    n=$(python3 - "$d" <<'PYEOF'
import re, sys
t = open(sys.argv[1] + "/constant/polyMesh/boundary").read()
print(re.search(r"\n\s*inletWalls\s*\n\s*\{[^}]*?nFaces\s+(\d+)", t).group(1))
PYEOF
)
    rm -rf "$d/comms"
    # Writable by an OpenFOAM run as another user (MAKE_REFERENCE).
    mkdir -p "$d/comms/coupleGroup" "$d/comms/archive"
    chmod -R a+rwX "$d/comms"
    python3 "$SLAVE" "$d" T coupleGroup "$n:externalCoupledTemperature" 300 > "$d/log.slave" 2>&1 &
    pid=$!
    if ! (cd "$d" && "$@" > log.solver 2>&1); then
        kill "$pid" 2>/dev/null || true
        wait "$pid" 2>/dev/null || true
        return 1
    fi
    wait "$pid" || { echo "the external program failed"; tail "$d/log.slave"; return 1; }
}

# exchanged <vela case> <reference archive dir>
exchanged() {
    python3 - "$1/comms/archive" "$2" <<'PYEOF'
import os, sys
a, b = sys.argv[1], sys.argv[2]
fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
if fa != fb or not fb:
    sys.exit(f"  exchanged files differ: {fa} vs {fb}")
worst = 0.0
for f in fb:
    la = open(os.path.join(a, f)).read().splitlines()
    lb = open(os.path.join(b, f)).read().splitlines()
    if [l for l in la if l.startswith("#")] != [l for l in lb if l.startswith("#")]:
        sys.exit(f"  {f}: headers differ")
    x = [[float(v) for v in l.split()] for l in la if l.strip() and not l.startswith("#")]
    y = [[float(v) for v in l.split()] for l in lb if l.strip() and not l.startswith("#")]
    if [len(r) for r in x] != [len(r) for r in y]:
        sys.exit(f"  {f}: shapes differ")
    for j in range(len(y[0])):
        scale = max(abs(r[j]) for r in y) or 1.0
        worst = max([worst] + [abs(p[j] - q[j]) / scale for p, q in zip(x, y)])
print(f"  exchanged files ({len(fb)}): max rel diff per column {worst:.2e}")
sys.exit(1 if worst > 1e-8 else 0)
PYEOF
}

SWITCH='Tref { type expression; expression #{ arg() <= 0.01 ? 300 : 320 #}; }'
case_dir="$WORK/sqBendTref"
bend "$case_dir" "$SWITCH"
if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    of="$WORK/sqBendTref.of"
    rm -rf "${of:?}"
    cp -r "$case_dir" "$of"
    chmod -R a+rwX "$of"
    # shellcheck disable=SC2086
    run "$of" $OF2412_RUN "$of" rhoPimpleFoam || { echo "OpenFOAM v2412 failed"; tail "$of/log.solver"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/archive"
    for f in "$of"/comms/archive/*; do gzip -n -9 -c "$f" > "$REF/archive/$(basename "$f").gz"; done
    for f in $FIELDS; do
        python3 - "$of/0.02/$f" <<'PYEOF' | gzip -n -9 > "$REF/$f.gz"
import sys
s = open(sys.argv[1]).read()
sys.stdout.write(s[:s.index("boundaryField")] + "boundaryField\n{\n}\n")
PYEOF
    done
    grep -q "status=done" "$of/comms/OpenFOAM.lock"
    echo "== reference written ($(ls "$REF/archive" | wc -l) exchanges)"
fi
ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref/archive" "$ref/0.02"
for f in "$REF"/archive/*.gz; do gunzip -c "$f" > "$ref/archive/$(basename "$f" .gz)"; done
for f in $FIELDS; do gunzip -c "$REF/$f.gz" > "$ref/0.02/$f"; done

fail=0
v="$WORK/sqBendTref.vela"
rm -rf "${v:?}"
cp -r "$case_dir" "$v"
run "$v" env VELA_SOLVER_SELECTION=exact "$BUILD/vela" -strict -case . || { echo "vela failed"; tail "$v/log.solver"; exit 1; }
echo "== sqBendTref (rhoPimpleFoam, Tref switching at t = 0.01), against OpenFOAM v2412"
# shellcheck disable=SC2086
python3 "$COMPARE" "$v/0.02" "$ref/0.02" 1e-8 $FIELDS || fail=1
exchanged "$v" "$ref/archive" || fail=1
if grep -q "status=done" "$v/comms/OpenFOAM.lock"; then echo "  lock file at the end: status=done"; else echo "  lock file at the end: $(cat "$v/comms/OpenFOAM.lock")"; fail=1; fi
c="$WORK/sqBendTref.control"
bend "$c" "Tref 300;"
run "$c" env VELA_SOLVER_SELECTION=exact "$BUILD/vela" -strict -case . || { echo "control run failed"; tail "$c/log.solver"; exit 1; }
if exchanged "$c" "$ref/archive" > "$c/compare.txt" 2>&1; then
    echo "  must-fail control (Tref 300 throughout): PASSED the comparison, so the gate cannot see the switch"
    cat "$c/compare.txt"
    fail=1
else
    echo "  must-fail control (Tref 300 throughout): detected (as required)"
fi
if [ "$fail" = 0 ]; then echo "v2412 externalCoupledTemperature Tref: matches OpenFOAM v2412"; else echo "v2412 externalCoupledTemperature Tref: FAILED"; exit 1; fi
