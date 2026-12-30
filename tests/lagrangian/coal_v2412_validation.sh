#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of coalChemistryFoam in its OpenFOAM v2412 form against
# stored v2412 results, on the tutorial lagrangian/coalChemistryFoam/
# simplifiedSiwek (copied from the v1912 tutorial at run time with a v2412
# controlDict banner and the RosinRammler `lambda` keyword, as the v2412
# tutorial has it).
#
# v2412 rules checked (all v2412 clouds):
# - particle::locate tracks from the exact cell centre through each tet of
#   the cell until one holds the position (v1912 tracked from almost the
#   centre of the first tet and could leave the parcel on a tet face);
# - trackToStationaryTri hits a tet face only where Tx1 < -detA*SMALL, with
#   no negative-space displacement factor.
# In v1912 the parcels then took a near-zero first step that set their heat
# capacity from the composition; in v2412 the first real step heats them
# with Cp0 (the coal parcels' temperatures differ by 1% otherwise).
#
# Changes to the tutorial (the same in both codes): 10 fixed steps of
# 1e-4 s, written at the end with 17 digits, every linear solver PBiCGStab
# (DILU) or PCG (DIC) converged to 1e-14, no function objects or cloud
# functions.
#
# Compared at 1 ms: every coal and limestone parcel by origId to 1e-8 and
# the carrier fields to 1e-8.
#
# A second run sets v2412's RanzMarshall coefficients a, b, m, n (Nu = a +
# b Re^m Pr^n) in the coal cloud, against v2412's run with them.
#
# Must-fail control: coal Cp0 4187 -> 4186 (seen only through v2412's first
# step).
#
# Usage: tests/lagrangian/coal_v2412_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.

set -eo pipefail
trap 'echo "coal_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: coal_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/coalV2412.tar.gz"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
END=0.001
FIELDS="U T p k epsilon O2 CH4 H2O CO2 G"
CFIELDS="positions,U,d,T,nParticle,Cp,age"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/coalChemistryFoam/simplifiedSiwek" ]; then
        TUT=$d/lagrangian/coalChemistryFoam/simplifiedSiwek
        break
    fi
done
[ -n "$TUT" ] || { echo "the simplifiedSiwek tutorial was not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== tutorial: $TUT, work dir: $WORK"

RM="a 4.0; b 0.9; m 0.55; n 0.3;"

mk() {  # mk <dir> <Cp0> [RanzMarshall coefficients]
    local d="$1"
    rm -rf "${d:?}"
    cp -r "$TUT" "$d"
    chmod -R u+w "$d"
    rm -rf "${d:?}"/log.* "$d/constant/polyMesh"
    [ -d "$d/0.orig" ] && { rm -rf "${d:?}/0"; cp -r "$d/0.orig" "$d/0"; }
    python3 - "$d" "$END" "$2" "${3:-}" <<'PY'
import re, sys
d, end, cp0, rm = sys.argv[1:5]
def sub(p, pat, rep, flags=0, count=0):
    s = open(p).read()
    s2, n = re.subn(pat, rep, s, count=count, flags=flags)
    assert n, (p, pat)
    open(p, "w").write(s2)
p = d + "/system/controlDict"
s = open(p).read()
s = "/*  Version:  v2412  */\n" + s[s.index("FoamFile"):]
for k, v in (("endTime", end), ("deltaT", "1e-4"), ("writeControl", "timeStep"), ("writeInterval", "10"),
             ("adjustTimeStep", "no"), ("writeFormat", "ascii"), ("writePrecision", "17")):
    s, n = re.subn(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
    if k != "adjustTimeStep":
        assert n, k
s = re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
open(p, "w").write(s)
for c in ("coalCloud1", "limestoneCloud1"):
    p = "%s/constant/%sProperties" % (d, c)
    sub(p, r"\ncloudFunctions\s*\{.*", "\ncloudFunctions\n{\n}\n", re.S)
    sub(p, r"(RosinRammlerDistribution\s*\{[^}]*?)\bd(\s+[0-9.eE+-]+;)", r"\g<1>lambda\g<2>", re.S)
sub(d + "/constant/coalCloud1Properties", r"\n(\s*)Cp0(\s+)4187;", r"\n\g<1>Cp0\g<2>%s;" % cp0)
if rm:
    sub(d + "/constant/coalCloud1Properties", r"(RanzMarshallCoeffs\s*\{)", r"\g<1> %s" % rm)
p = d + "/system/fvSolution"
sub(p, r"solver\s+(GAMG|smoothSolver);", "solver PBiCGStab; preconditioner DILU;")
s = open(p).read()
s = re.sub(r"smoother\s+\w+;", "", s)
s = re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[^;]+;", "relTol 0;", s)
s = re.sub(r"maxIter\s+[^;]+;", "", s)
s = s.replace("relTol 0;", "relTol 0; maxIter 5000;")
open(p, "w").write(s)
PY
    (
        cd "$d"
        "$BUILD/vela" blockMesh > log.blockMesh 2>&1
        "$BUILD/vela" topoSet > log.topoSet 2>&1
    ) || { echo "case set-up failed ($d)"; tail "$d"/log.*; exit 1; }
}

extract() {  # extract <case dir> <out dir>
    mkdir -p "$2/$END"
    for f in $FIELDS; do cp "$1/$END/$f" "$2/$END/"; done
    for c in coalCloud1 limestoneCloud1; do
        mkdir -p "$2/$END/lagrangian/$c"
        for f in ${CFIELDS//,/ } origId origProcId; do cp "$1/$END/lagrangian/$c/$f" "$2/$END/lagrangian/$c/"; done
    done
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v coalChemistryFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${WORK:?}/ref"
    mk "$WORK/of" 4187
    (cd "$WORK/of" && coalChemistryFoam > log.run 2>&1) || { echo "OpenFOAM failed"; tail "$WORK/of/log.run"; exit 1; }
    extract "$WORK/of" "$WORK/ref/siwek"
    mk "$WORK/of_rm" 4187 "$RM"
    (cd "$WORK/of_rm" && coalChemistryFoam > log.run 2>&1) || { echo "OpenFOAM failed"; tail "$WORK/of_rm/log.run"; exit 1; }
    extract "$WORK/of_rm" "$WORK/ref/siwekRanzMarshall"
    tar -C "$WORK/ref" -czf "$REF" siwek siwekRanzMarshall
    echo "== reference written: $REF"
    exit 0
fi

[ -f "$REF" ] || { echo "missing reference $REF"; exit 1; }
rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
tar -C "$WORK/ref" -xzf "$REF"

fail=0
run() {  # run <dir> <Cp0> [RanzMarshall coefficients]
    mk "$1" "$2" "${3:-}"
    (cd "$1" && "$BUILD/vela" -strict > log.run 2>&1) || { echo "vela failed ($1)"; tail -20 "$1/log.run"; exit 1; }
}
v="$WORK/vela"
run "$v" 4187
echo "-- simplifiedSiwek: $END s"
for c in coalCloud1 limestoneCloud1; do
    python3 "$HERE/compare_cloud.py" "$WORK/ref/siwek/$END/lagrangian/$c" "$v/$END/lagrangian/$c" 1e-8 "$CFIELDS" || fail=1
done
# shellcheck disable=SC2086
python3 "$SOLVERS/compare_fields.py" "$v/$END" "$WORK/ref/siwek/$END" 1e-8 $FIELDS || fail=1

# v2412 RanzMarshall Nu = a + b Re^m Pr^n with the case's coefficients (v1912
# and Vela before: 2 + 0.6 sqrt(Re) cbrt(Pr) whatever they were).
v="$WORK/vela_rm"
run "$v" 4187 "$RM"
echo "-- simplifiedSiwek, RanzMarshall $RM"
for c in coalCloud1 limestoneCloud1; do
    python3 "$HERE/compare_cloud.py" "$WORK/ref/siwekRanzMarshall/$END/lagrangian/$c" "$v/$END/lagrangian/$c" 1e-8 \
        "$CFIELDS" || fail=1
done
# shellcheck disable=SC2086
python3 "$SOLVERS/compare_fields.py" "$v/$END" "$WORK/ref/siwekRanzMarshall/$END" 1e-8 $FIELDS || fail=1

ctl="$WORK/vela_control"
run "$ctl" 4186
if python3 "$HERE/compare_cloud.py" "$WORK/ref/siwek/$END/lagrangian/coalCloud1" "$ctl/$END/lagrangian/coalCloud1" 1e-8 \
    "$CFIELDS" > "$ctl/compare.txt" 2>&1; then
    echo "  must-fail control (coal Cp0 4187 -> 4186): PASSED the comparison, so the gate cannot see the change"
    fail=1
else
    echo "  must-fail control (coal Cp0 4187 -> 4186): detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "coalChemistryFoam v2412 validation: FAILED"
    exit 1
fi
echo "coalChemistryFoam v2412 validation: PASSED"
