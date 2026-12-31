#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's particle tracking, used for cases
# whose controlDict banner names v2412 (io::v2412Dialect()). v2412 locates a
# new particle from its cell's centre starting in the tet a trial track goes
# furthest in (v1912: the cell's first face), hits a tet face only below
# -detA*SMALL (v1912: any negative normal value, displacements scaled by
# 1.01 in inverted tets) and stops a particle that tracks backwards through
# 10 tets. A particle placed exactly on a face therefore lands in the other
# cell, which changes the carrier volume fraction.
#
# The case is the DPMFoam Goldschmidt tutorial (pairCollision,
# ErgunWenYuDrag) on a coarser mesh (2 x 10 x 30) with 1053 parcels, most of
# them on internal faces. 5 steps with converged linear solvers. OpenFOAM
# v1912, which CI installs, has no v2412, so the fields are compared with
# what OpenFOAM v2412 computed for the same case, stored in
# tests/lagrangian/data/v2412Tracking (17 digits); TOL 1e-9.
# Checks: the log names the v2412 forms; the same case with a v1912 banner
# must FAIL against the reference (alpha.air is percent off).
#
# The same case with a v2212 banner is compared with what OpenFOAM v2212
# computed (tests/lagrangian/data/v2212Tracking): ESI's tracking changed to
# these rules in v2012 (and locate's VSMALL shift in v2106).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs);
# RELEASE=v2212 with OpenFOAM v2212 sourced writes the v2212 one.
#
# Usage: tests/lagrangian/v2412_tracking_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_tracking_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_tracking_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Tracking"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-9
END=0.0001
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/DPMFoam/Goldschmidt" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/DPMFoam/Goldschmidt"

edit() {  # file python-expression-on-s
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

makeCase() {  # <dir> <release>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    chmod -R u+w "$c"
    rm -rf "$c/constant/polyMesh"
    edit "$c/system/blockMeshDict" "s.replace('(2 30 90)', '(2 10 30)')"
    # The banner names the release; the tutorial's controlDict starts with one.
    sed -i "0,/Version:  v[0-9]*/s//Version:  $2/" "$c/system/controlDict"
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in the tutorial's controlDict"; exit 1; }
    edit "$c/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $END;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $END;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteControl\s+[^;]*;', '\nwriteControl runTime;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
    edit "$c/system/fvSolution" "re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-15;', s)"
    edit "$c/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)"
    edit "$c/system/fvSolution" "s.replace('solver          GAMG;', 'solver          PCG;').replace('smoother        GaussSeidel;', 'preconditioner  DIC;\n        maxIter         5000;')"
    # Parcels on a lattice: x on the internal face plane x = 0 and off it,
    # y on the internal faces, z on the faces and halfway between them.
    python3 - "$c/constant/kinematicCloudPositions" <<'PY'
import sys
pts = []
for k in range(1, 40):
    z = 7.5 * k
    for j in range(1, 10):
        y = -75 + 15 * j
        for x in (-3.75, 0.0, 3.75):
            pts.append((x * 1e-3, y * 1e-3, z * 1e-3))
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n")
    f.write(f"{len(pts)}\n(\n")
    for p in pts:
        f.write("(%.17g %.17g %.17g)\n" % p)
    f.write(")\n")
PY
}

c="$WORK/v2412"
makeCase "$c" v2412
if [ -n "$MAKE_REFERENCE" ]; then
    REL=${RELEASE:-v2412}
    REF="$HERE/data/${REL}Tracking"
    c="$WORK/$REL"
    makeCase "$c" "$REL"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && DPMFoam > log.DPMFoam 2>&1)
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    cp "$c/$END/alpha.air" "$c/$END/U.air" "$c/$END/p" "$REF/"
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1/log.vela"; exit 1; }
}

fail=0
run "$c"
echo "== v2412 banner: fields at $END against OpenFOAM v2412"
grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
    { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
$FIELDS "$c/$END" "$REF" $TOL alpha.air U.air p || fail=1

echo "== v2212 banner: fields at $END against OpenFOAM v2212"
c="$WORK/v2212"
makeCase "$c" v2212
run "$c"
$FIELDS "$c/$END" "$HERE/data/v2212Tracking" $TOL alpha.air U.air p || fail=1

echo "== control: v1912 banner (must fail)"
o="$WORK/v1912"
makeCase "$o" v1912
run "$o"
if $FIELDS "$o/$END" "$REF" $TOL alpha.air > /dev/null; then
    echo "  v1912 banner: alpha.air matches the v2412 reference  FAILED"; fail=1
else
    echo "  v1912 banner: alpha.air differs from the v2412 reference, as it should"
fi

[ $fail -eq 0 ] && echo "v2412 particle tracking: matches OpenFOAM v2412" || { echo "v2412 particle tracking: FAILED"; exit 1; }
