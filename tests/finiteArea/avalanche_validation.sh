#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the avalanche module (the OpenFOAM v1912
# modules/avalanche: slopeMesh, releaseAreaMapping, faSavageHutterFoam)
# against stored results of the module built on OpenFOAM v1912.
#
# Case (authored for this gate, tests/finiteArea/avalanche/make_case.py): a
# SimpleSlope of 40 x 16 cells, release areas of every releaseAreaMapping type
# (polygon, polygonlinear, sphere) and an entrainable layer, 0.6 s with
# adjustable time steps and every solve converged to 1e-15. Variants:
#
#   A  MuI friction, Erosionenergy entrainment       (the module's tutorials)
#   B  Voellmy, Ramms, pressureFeedback on
#   C  kt, Medina (relax), Stoppingprofile deposition
#   D  ManningStrickler, Front, hmin > 0
#   E  DarcyWeisbach, no entrainment, Euler ddt
#   F  PoliquenForterre, Erosionenergy, Stoppingprofile, Euler ddt
#
# Checked against tests/finiteArea/data/avalanche-v1912.tar.gz (17 digits):
#   - slopeMesh's polyMesh identical after the header (points written at the
#     case's writePrecision);
#   - releaseAreaMapping's h, hentrain, H and Hentrain to 1e-12;
#   - h, Us, pb and hentrain at 0.6 s to 1e-6 of the largest value. The
#     front's near-dry cells (h ~ 1e-6) amplify last-bit differences: OpenFOAM
#     against itself with another linear-solver tolerance differs by about
#     1e-8 there, as VelaCFD does.
# Must-fail control: A with rho 1451.45 instead of 1450.
#
# Usage: tests/finiteArea/avalanche_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "avalanche_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: avalanche_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
tar xzf "$HERE/data/avalanche-v1912.tar.gz" -C "$WORK/ref"
REF="$WORK/ref/avalanche"

# body <file>: the file after its FoamFile header, blank lines left out
body() {
    awk 'f && NF; /^\/\/ \* \* \*/ { f = 1 }' "$1"
}

# run <dir> <variant> [rho]
run() {
    local d=$1
    rm -rf "${d:?}"
    python3 "$HERE/avalanche/make_case.py" "$d" "$2" ${3:+"$3"}
    (cd "$d" && "$BUILD/vela" slopeMesh -case . > log.slopeMesh 2>&1 &&
        "$BUILD/vela" makeFaMesh -case . > log.makeFaMesh 2>&1 &&
        "$BUILD/vela" releaseAreaMapping -case . > log.releaseAreaMapping 2>&1 &&
        cp -r 0 0.release &&
        OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} "$BUILD/vela" -strict -case . > log.vela 2>&1) ||
        { echo "  $2: VelaCFD failed"; tail -n 20 "$d"/log.* 2>/dev/null; return 1; }
}

fail=0
echo "== slopeMesh and releaseAreaMapping"
run "$WORK/A" A
ok=0
for f in points faces owner neighbour boundary; do
    if ! cmp -s <(body "$WORK/A/constant/polyMesh/$f") <(body "$REF/mesh/$f"); then
        echo "  polyMesh/$f differs"; ok=1
    fi
done
python3 "$COMPARE" "$WORK/A/0.release" "$REF/release" 1e-12 h hentrain H Hentrain || ok=1
if [ $ok = 0 ]; then echo "  mesh and release areas: PASS"; else echo "  mesh and release areas: FAIL"; fail=1; fi

for v in A B C D E F; do
    echo "== variant $v"
    if { [ $v = A ] || run "$WORK/$v" $v; } &&
        python3 "$COMPARE" "$WORK/$v/0.6" "$REF/$v" "$TOL" h Us pb hentrain; then
        echo "  $v: PASS"
    else
        echo "  $v: FAIL"; fail=1
    fi
done

echo "== must-fail control: A with rho 1451.45"
run "$WORK/control" A 1451.45
if python3 "$COMPARE" "$WORK/control/0.6" "$REF/A" "$TOL" h Us pb hentrain > "$WORK/control.log" 2>&1; then
    echo "  control: NOT detected"; fail=1
else
    echo "  control: detected (as required)"
fi

[ $fail = 0 ] && echo "avalanche module (slopeMesh, releaseAreaMapping, faSavageHutterFoam) validation: PASS" ||
    { echo "avalanche module validation: FAIL"; exit 1; }
