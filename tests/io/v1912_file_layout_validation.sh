#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the layout of the files Vela writes in a v1912 case,
# against files written by OpenFOAM v1912, and of reading Vela's older
# layout back.
#   - OpenFOAM v1912's UList::writeList: a list of more than 10 entries as
#     "List<T> " newline "N" newline "(" ... ")" newline ";", a shorter one
#     of scalars, vectors or tensors on one line "N(...)", an empty one
#     "nonuniform 0()"; binary "\nN\n(bytes)";
#   - two blank lines after the dimensions ("oriented" right after them);
#   - v1912 written forms: nut wall functions with Cmu, kappa and E,
#     epsilonWallFunction with lowReCorrection first, an empty patch's face
#     field value.
#
# Case: a two-block mesh of 16 cells with patches of 1, 3 and 4 faces and an
# empty patch, v1912 simpleFoam kEpsilon, 5 iterations, function objects
# grad(U), vorticity, turbulenceFields (R, nuEff), wallShearStress.
# Checked: byte for byte from FoamFile on (Vela's banner is its own) the
# cell centres and volumes (writeCellCentres, writeCellVolumes) and the
# mesh files, ASCII and binary, against OpenFOAM v1912's; the layout (text
# with numbers masked) of ten written fields after iteration 5; a restart
# from iteration 3 files in Vela's older layout ("List<T> N" + newline +
# "(" ... ");") gives the same fields as a restart from the new layout and
# as the straight run.
# Must-fail control: the older-layout files against the v1912 layout.
#
# Usage: tests/io/v1912_file_layout_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v1912_file_layout_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v1912_file_layout_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v1912FileLayout"
COMPARE="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1
V="$BUILD/vela"
FIELDS="U epsilon grad(U) k nut p phi turbulenceProperties:R vorticity wallShearStress"

mask() {  # the text from FoamFile on, numbers masked
    python3 - "$1" <<'P'
import re, sys
s = open(sys.argv[1]).read()
s = s[s.index('FoamFile'):]
print(re.sub(r'(?<![\w.<])[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?(?![\w.>])', 'N', s), end='')
P
}

rm -rf "${WORK:?}/base" "$WORK/exact" "$WORK/old3" "$WORK/run"
tar -xzf "$REF/case.tar.gz" -C "$WORK"
tar -xzf "$REF/exact.tar.gz" -C "$WORK"
tar -xzf "$REF/oldLayout3.tar.gz" -C "$WORK"

fail=0
for fmt in ascii binary; do
    echo "== $fmt: cell centres, volumes and mesh files (must be byte for byte OpenFOAM v1912's)"
    rm -rf "${WORK:?}/c_$fmt"
    cp -r "$WORK/base" "$WORK/c_$fmt"
    sed -i "s/^writeFormat .*/writeFormat     $fmt;/" "$WORK/c_$fmt/system/controlDict"
    (cd "$WORK/c_$fmt" && "$V" blockMesh > log.blockMesh 2>&1 &&
        "$V" postProcess -func writeCellCentres -time 0 > log.pp 2>&1 &&
        "$V" postProcess -func writeCellVolumes -time 0 >> log.pp 2>&1) || { echo "  vela failed"; fail=1; continue; }
    for f in 0/C 0/V constant/polyMesh/points constant/polyMesh/faces constant/polyMesh/owner constant/polyMesh/boundary; do
        if cmp -s "$WORK/exact/$fmt/$(basename $f)" <(sed -n '/^FoamFile/,$p' "$WORK/c_$fmt/$f"); then
            echo "  $f: identical"
        else
            echo "  $f: differs  FAILED"; fail=1
        fi
    done
done

echo "== layout of the fields after iteration 5 (must match OpenFOAM v1912's)"
cp -r "$WORK/base" "$WORK/run"
(cd "$WORK/run" && "$V" blockMesh > log.blockMesh 2>&1 && "$V" > log.run 2>&1) || { echo "  vela failed"; tail -5 "$WORK/run/log.run"; exit 1; }
for f in $FIELDS; do mask "$WORK/run/5/$f"; echo "@@@@"; done > "$WORK/forms5.txt"
if cmp -s "$REF/forms5.txt" "$WORK/forms5.txt"; then
    echo "  $FIELDS: identical"
else
    echo "  differs  FAILED"; diff "$REF/forms5.txt" "$WORK/forms5.txt" | head -12; fail=1
fi

restart() {  # <dir> <time-3 directory to start from>
    rm -rf "${1:?}"
    cp -r "$WORK/run" "$1"
    rm -rf "$1/3" "$1/5" "$1/postProcessing"
    cp -r "$2" "$1/3"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$V" > log.restart 2>&1) || { echo "  restart failed:"; tail -5 "$1/log.restart"; return 1; }
}
echo "== restart from Vela's older layout (must equal the new-layout restart and the straight run)"
rm -rf "${WORK:?}/mid"
cp -r "$WORK/base" "$WORK/mid"
sed -i 's/^endTime .*/endTime         3;/; s/^writeInterval .*/writeInterval   3;/' "$WORK/mid/system/controlDict"
(cd "$WORK/mid" && "$V" blockMesh > log.blockMesh 2>&1 && "$V" > log.run 2>&1) || { echo "  vela failed"; exit 1; }
if restart "$WORK/rOld" "$WORK/old3/3" && restart "$WORK/rNew" "$WORK/mid/3" &&
    python3 "$COMPARE" "$WORK/rNew/5" "$WORK/rOld/5" 0 U p k epsilon nut &&
    python3 "$COMPARE" "$WORK/run/5" "$WORK/rOld/5" 1e-12 U p k epsilon nut; then
    echo "  same"
else
    echo "  differs  FAILED"; fail=1
fi

echo "== control: the older-layout U against the v1912 layout (must FAIL)"
if cmp -s <(mask "$WORK/old3/3/U" | sed 's/"N"/"T"/') <(mask "$WORK/mid/3/U" | sed 's/"N"/"T"/'); then
    echo "  control matched: the check is blind  FAILED"; fail=1
else
    echo "  detected (as required)"
fi

[ $fail = 0 ] && echo "v1912FileLayout gate: PASS" || { echo "v1912FileLayout gate: FAIL"; exit 1; }
