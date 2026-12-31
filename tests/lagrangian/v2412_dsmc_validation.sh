#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of dsmcFoam in cases whose controlDict banner names
# OpenFOAM v2412 (io::v2412Dialect()). v2412 draws the random numbers of a
# point in a tet (barycentric01: s, t, u) and on a triangle
# (barycentric2D01: s, t) in order; v1912, built with GCC, draws them right
# to left. dsmcInitialise and the FreeStream inflow both use them, and v2412
# also tracks the molecules with its own particle tracking.
#
# The case is the freeSpaceStream tutorial: dsmcInitialise, then 20 steps.
# OpenFOAM v1912, which CI installs, has no v2412, so the fields are compared
# with what OpenFOAM v2412 computed for the same case, stored in
# tests/lagrangian/data/v2412Dsmc (17 digits); DSMC is exact (TOL 0).
# Checks: the log names the v2412 forms; the same case with a v1912 banner
# must FAIL against the reference.
#
# The same case with a v2212 banner is compared with what OpenFOAM v2212
# computed (tests/lagrangian/data/v2212Dsmc): v2412's draw order arrived in
# v2006 and its tracking in v2012, so a v2212 case gets both.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs);
# RELEASE=v2212 with OpenFOAM v2212 sourced writes the v2212 one.
#
# Usage: tests/lagrangian/v2412_dsmc_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_dsmc_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_dsmc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Dsmc"
FIELDS="$HERE/../solvers/compare_fields.py"
FIELD_LIST="dsmcRhoN rhoN linearKE"
END=2e-05
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/discreteMethods/dsmcFoam/freeSpaceStream" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/discreteMethods/dsmcFoam/freeSpaceStream"

makeCase() {  # <dir> <release>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    chmod -R u+w "$c"
    rm -rf "$c/constant/polyMesh"
    python3 - "$c/system/controlDict" "$2" "$END" <<'PY'
import re, sys
p, release, end = sys.argv[1:4]
s = open(p).read()
# The tutorial's controlDict has no banner; the banner names the release.
s = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
     "| =========                 |                                                 |\n"
     "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
     "|  \\\\    /   O peration     | Version:  %s                                 |\n"
     "\\*---------------------------------------------------------------------------*/\n" % release) + s
for key, val in (("endTime", end), ("writeInterval", end), ("writePrecision", "17"),
                 ("writeControl", "runTime")):
    s2 = re.sub(r"\n" + key + r"\s+[^;]*;", "\n" + key + " " + val + ";", s)
    if s2 == s and key != "writeControl":
        sys.exit("no " + key + " in " + p)
    s = s2
open(p, "w").write(s)
PY
}

c="$WORK/v2412"
makeCase "$c" v2412
if [ -n "$MAKE_REFERENCE" ]; then
    REL=${RELEASE:-v2412}
    REF="$HERE/data/${REL}Dsmc"
    c="$WORK/$REL"
    makeCase "$c" "$REL"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && dsmcInitialise > log.dsmcInitialise 2>&1 && dsmcFoam > log.dsmcFoam 2>&1)
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FIELD_LIST; do cp "$c/$END/$f" "$REF/"; done
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" dsmcInitialise -strict > log.dsmcInitialise 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1"/log.*; exit 1; }
}

fail=0
run "$c"
echo "== v2412 banner: fields at $END against OpenFOAM v2412"
grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
    { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
python3 "$FIELDS" "$c/$END" "$REF" 0 $FIELD_LIST || fail=1

echo "== v2212 banner: fields at $END against OpenFOAM v2212"
c="$WORK/v2212"
makeCase "$c" v2212
run "$c"
python3 "$FIELDS" "$c/$END" "$HERE/data/v2212Dsmc" 0 $FIELD_LIST || fail=1

echo "== control: v1912 banner (must fail)"
o="$WORK/v1912"
makeCase "$o" v1912
run "$o"
if python3 "$FIELDS" "$o/$END" "$REF" 0 $FIELD_LIST > /dev/null; then
    echo "  v1912 banner: the fields match the v2412 reference  FAILED"; fail=1
else
    echo "  v1912 banner: the fields differ from the v2412 reference, as it should"
fi

[ $fail -eq 0 ] && echo "v2412 dsmcFoam: matches OpenFOAM v2412" || { echo "v2412 dsmcFoam: FAILED"; exit 1; }
