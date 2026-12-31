#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Restart gate of a v2412 area film (velocityFilmShell walls) with backward
# time stepping: v2412's pitzDailyWithSprinklers (kinematicParcelFoam,
# sprinklers from t = 0, fixed dt 1e-3, tight solvers) run 0 -> 0.01 s and
# restarted to 0.02 s. The restart reads U_0, whose velocityFilmShell patch
# field replaced the wall's own one as its film region's member and, when
# dropped, left the wall out ("the finite-area mesh has faces on a patch
# that is not a velocityFilmShell"): Vela stopped. p and the film's hf_film
# and Uf_film must match OpenFOAM v2412's own restart (stored, 10 digits)
# within 1e-8 (they agree to ~1e-12).
#
# Usage: tests/film/v2412_area_film_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_area_film_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_area_film_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/areaFilmBackwardRestart2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1

d="$WORK/case"
rm -rf "$d"; cp -r "$DATA/case" "$d"
(cd "$d" &&
    "$VELA" blockMesh > log.blockMesh 2>&1 &&
    "$VELA" makeFaMesh > log.makeFaMesh 2>&1 &&
    "$VELA" foamDictionary -entry endTime -set 0.01 system/controlDict > /dev/null &&
    "$VELA" > log.run1 2>&1 &&
    "$VELA" foamDictionary -entry endTime -set 0.02 system/controlDict > /dev/null &&
    "$VELA" > log.run2 2>&1) || { tail -n 20 "$d"/log.*; echo "FAIL: the restarted run stopped"; exit 1; }

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r/finite-area"
for f in p finite-area/hf_film finite-area/Uf_film; do gunzip -c "$DATA/reference/$f.gz" > "$r/$f"; done
fail=0
python3 "$FIELDS" "$d/0.02" "$r" "$TOL" p || fail=1
python3 "$FIELDS" "$d/0.02/finite-area" "$r/finite-area" "$TOL" hf_film Uf_film || fail=1
if [ $fail = 0 ]; then echo "== v2412 area film restart validation: PASS"; else echo "== v2412 area film restart validation: FAIL"; exit 1; fi
