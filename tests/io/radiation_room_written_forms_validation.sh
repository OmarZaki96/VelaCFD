#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the written form of a buoyant room with fvDOM
# radiation, in a v2412 case and the same case as v1912:
#   - greyDiffusiveRadiation (the rays): refValue, refGradient,
#     valueFraction (and v2412's source) as set by the radiation solve;
#   - compressible::alphatWallFunction: Prt (v1912 always, v2412 only if
#     not 0.85);
#   - turbulentMixingLengthFrequencyInlet: mixingLength, phi and k;
#   - v1912 omegaWallFunction: blended and beta1 before the type;
#   - v1912 wallHeatFlux: set on every patch that is not coupled (v2412
#     on the walls), with zero conduction on an outlet's outflow faces.
#
# Case: OpenFOAM v2412's hotRadiationRoomFvDOM made coarse (a hot box in a
# room, inlet and outlet vents cut with topoSet and createPatch),
# buoyantSimpleFoam, kOmegaSST, fvDOM with 4 rays solved every 5
# iterations, 10 iterations.
# Checked: the written form (text without its numbers, field_forms.py) of
# T, alphat, k, omega, G, two rays, qr and wallHeatFlux after iteration 10
# against stored OpenFOAM v2412 and v1912 runs; the boundary numbers of
# wallHeatFlux and of a ray (its coefficients) to 1e-7.
# Must-fail control: the v2412 run's files against the v1912 forms.
#
# Usage: tests/io/radiation_room_written_forms_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "radiation_room_written_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: radiation_room_written_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/radiationRoomWrittenForms"
FORMS="$HERE/field_forms.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FILES="T alphat k omega G ILambda_0_0 ILambda_9_0 qr wallHeatFlux"

rm -rf "${WORK:?}/case" "$WORK/c24" "$WORK/c19"
tar -xzf "$REF/case.tar.gz" -C "$WORK"
cp -r "$WORK/case" "$WORK/c24"
mv "$WORK/case" "$WORK/c19"
grep -rl 'Version:  v2412' "$WORK/c19" | xargs sed -i 's/Version:  v2412 /Version:  v1912 /'

fail=0
for v in 24 19; do
    [ $v = 24 ] && name=v2412 || name=v1912
    echo "== $name written forms (must match OpenFOAM $name)"
    bash "$WORK/mk.sh" "$WORK/c$v" "$BUILD/vela" || { echo "  vela failed:"; tail -5 "$WORK/c$v/log.run"; fail=1; continue; }
    (cd "$WORK/c$v/10" && python3 "$FORMS" forms $FILES) > "$WORK/forms$v.txt"
    if cmp -s "$REF/forms$v.txt" "$WORK/forms$v.txt"; then
        echo "  $FILES: identical"
    else
        echo "  differs  FAILED"
        diff "$REF/forms$v.txt" "$WORK/forms$v.txt" | cut -c1-400 | head -8
        fail=1
    fi
    for f in wallHeatFlux ILambda_0_0; do
        r="$REF/$f$v.gz"; [ -f "$r" ] || r="$REF/$f.$v.gz"
        gunzip -c "$r" > "$WORK/ref_$f$v"
        echo "  $f boundary numbers:"
        python3 "$FORMS" numbers "$WORK/ref_$f$v" "$WORK/c$v/10/$f" 1e-7 || { echo "  FAILED"; fail=1; }
    done
done

echo "== control: v2412 files against the v1912 forms (must FAIL)"
if cmp -s "$REF/forms19.txt" "$WORK/forms24.txt"; then
    echo "  control matched: the check is blind  FAILED"; fail=1
else
    echo "  detected (as required)"
fi

[ $fail = 0 ] && echo "radiationRoomWrittenForms gate: PASS" || { echo "radiationRoomWrittenForms gate: FAIL"; exit 1; }
