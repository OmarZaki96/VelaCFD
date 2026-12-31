#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of how a v2412 solver writes the wall conditions of a
# buoyant room back, and that it reads them again on a restart:
#   - externalWallHeatFluxTemperature (coefficient mode with a wall layer):
#     h (a PatchFunction1) and Ta (a Function1) as "constant <value>",
#     thicknessLayers/kappaLayers as "List<scalar> N(...)";
#   - nutkWallFunction and omegaWallFunction with their blending written
#     (stepwise for nut, binomial with n 2 for omega when the case has none);
#   - the forces file of the floor at writePrecision 17 (writeFile's column
#     names padded to writePrecision + 8 characters).
#
# Case: OpenFOAM v2412's hotRoom (buoyantPimpleFoam) on 12x6x12 cells, a
# heated floor, the ceiling losing heat to 280 K through a 0.1 m layer,
# kOmegaSST, 2 steps.
# Checked: the boundaryField text (all lines but the numbers) of T, nut and
# omega after step 2 against stored OpenFOAM v2412 files; a restart from
# Vela's own step 1 against OpenFOAM v2412's restart from its step 1 (T and
# U after step 2, relative 1e-9). That restart reads the written forms
# back, and its dpdt starts from p_0 with a first-step (Euler)
# coefficient: createDpdt.H's fvc::ddt(p) at time index 1. (OpenFOAM's
# own restart is 6% from its straight run here: h has no old levels.)
# Must-fail control: the restart with h changed from 10 to 11 in the
# written step-1 T must give a different T.
#
# Usage: tests/io/v2412_wall_written_forms_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_wall_written_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_wall_written_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412WallWrittenForms"
COMPARE="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1

rm -rf "${WORK:?}/case" "$WORK/straight" "$WORK/restart" "$WORK/control"
tar -xzf "$REF/case.tar.gz" -C "$WORK"
mv "$WORK/case" "$WORK/straight"
(cd "$WORK/straight" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
    "$BUILD/vela" > log.run 2>&1) || { echo "vela failed:"; tail -5 "$WORK/straight/log.run"; exit 1; }

fail=0
echo "== written wall conditions after step 2 (must match OpenFOAM v2412)"
for f in T nut omega; do
    sed -n '/^boundaryField/,$p' "$WORK/straight/1/$f" | grep -v '^[-0-9. ()e+]*$' > "$WORK/$f.txt"
    if cmp -s "$REF/$f.txt" "$WORK/$f.txt"; then
        echo "  $f: identical"
    else
        echo "  $f: differs from OpenFOAM v2412  FAILED"; diff "$REF/$f.txt" "$WORK/$f.txt" | head -12; fail=1
    fi
done

restart() {  # <dir> [sed on 0.5/T]
    rm -rf "${1:?}"
    cp -r "$WORK/straight" "$1"
    rm -rf "$1/1"
    [ -z "${2:-}" ] || sed -i "$2" "$1/0.5/T"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$BUILD/vela" > log.restart 2>&1) || { echo "  restart failed:"; tail -5 "$1/log.restart"; return 1; }
}

mkdir -p "$WORK/ref/1"
for f in T U; do gunzip -c "$REF/restart.$f.gz" > "$WORK/ref/1/$f"; done
echo "== forces file (must match OpenFOAM v2412's)"
python3 - "$REF/force.dat" "$WORK/straight/postProcessing/floorForces/0/force.dat" <<'P' || fail=1
import sys
a, b = (open(p).read().splitlines() for p in sys.argv[1:])
ha, hb = [l for l in a if l.startswith('#')], [l for l in b if l.startswith('#')]
if ha != hb:
    print('  header differs  FAILED'); [print('  < ' + x + '\n  > ' + y) for x, y in zip(ha, hb) if x != y]; sys.exit(1)
ra, rb = [l.split() for l in a if not l.startswith('#')], [l.split() for l in b if not l.startswith('#')]
if len(ra) != len(rb) or any(len(x) != len(y) for x, y in zip(ra, rb)):
    print('  rows differ in shape  FAILED'); sys.exit(1)
worst = max(abs(float(x) - float(y)) / max(abs(float(x)), 1e-3) for r, q in zip(ra, rb) for x, y in zip(r, q))
print(f'  header identical, values within {worst:.1e}')
sys.exit(0 if worst < 1e-7 else 1)
P

echo "== restart from Vela's step 1 (must match OpenFOAM v2412's restart)"
if restart "$WORK/restart" && python3 "$COMPARE" "$WORK/ref/1" "$WORK/restart/1" 1e-9 T U; then
    echo "  same as OpenFOAM v2412's restart"
else
    echo "  restart differs  FAILED"; fail=1
fi

echo "== restart with h 11 (must FAIL)"
grep -q 'h               constant 10;' "$WORK/straight/0.5/T" || { echo "  written h not found"; fail=1; }
if restart "$WORK/control" 's/h               constant 10;/h               constant 11;/' &&
    python3 "$COMPARE" "$WORK/ref/1" "$WORK/control/1" 1e-9 T > /dev/null; then
    echo "  control matched: the check is blind  FAILED"; fail=1
else
    echo "  detected (as required)"
fi

[ $fail = 0 ] && echo "v2412WallWrittenForms gate: PASS" || { echo "v2412WallWrittenForms gate: FAIL"; exit 1; }
