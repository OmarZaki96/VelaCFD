#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The utilities of OpenFOAM 13 tutorials whose Allrun runs decomposed, on a
# synthetic case (make_foundation_par_allrun_case.py), against the files
# OpenFOAM 13 wrote (stored gzipped in tests/utilities/data/
# foundationParAllrun; CI has no OpenFOAM 13):
#  - decomposePar: processorCyclic patches and their values (the cell
#    across the cyclic), U only as U.orig (decomposed as U),
#    outletPhaseMeanVelocity without a value, the tangentialVelocity
#    Function1 of pressureInletOutletVelocity;
#  - setFields -parallel on 2 processes (internal fields: VelaCFD leaves
#    the processor patch values to the solver's start);
#  - foamDictionary -set "entry0/...=..., ..." on polyMesh/boundary (a file
#    that is a bare list), then -rename in the list form and with -entry
#    (the entry keeps its place), and -dict -merge <file> (foamMergeCase's
#    form: a sub-dictionary merged, "~name" removing an entry, a new entry);
#  - foamDictionary without -expand prints $variables, #calc and an #include
#    of a file not written yet as written, and takes -writePrecision;
#  - foamDictionary -set ... -output <file> writes the change to that file.
# Must-fail control: a setFields box one cell narrower must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_par_allrun_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_allrun_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_allrun_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationParAllrun"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1 OMP_NUM_THREADS=1

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

internals() {  # case -> processor*/0 fields up to their boundaryField
    local f
    for f in $(cd "$1" && ls -d processor*/0/* | sort); do
        echo "=== $f"
        sed -n '/^FoamFile/,/^boundaryField/p' "$1/$f"
    done
}

steps() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    (cd "$c" && "${V[@]}" decomposePar > log.decompose 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decompose" processor0 processor1
    (cd "$c" && mpirun -np 2 "${V[@]}" setFields -parallel > log.setFields 2>&1)
    internals "$c" > "$o/setFields"
    (cd "$c" && "${V[@]}" foamDictionary -set "entry0/bottom/type=wall, entry0/top/inGroups=List<word> 1(inlet)" \
        constant/polyMesh/boundary > log.foamDictionary 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/foamDictionary" constant/polyMesh/boundary
    (cd "$c" && "${V[@]}" foamDictionary constant/polyMesh/boundary -rename "entry0/bottom=floor, entry0/top=lid" \
        > log.rename 2>&1 && "${V[@]}" foamDictionary system/decomposeParDict -entry method -rename decompositionMethod \
        >> log.rename 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/rename" constant/polyMesh/boundary system/decomposeParDict
    printf '%s\n' 'FoamFile { format ascii; class dictionary; object decomposeParDict; }' \
        'simpleCoeffs { delta 0.001; }' '~decompositionMethod;' 'method simple;' > "$c/system/mergeDict"
    (cd "$c" && "${V[@]}" foamDictionary -dict -merge system/mergeDict system/decomposeParDict > log.merge 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/merge" system/decomposeParDict
    # Without -expand, OpenFOAM reads with function entries disabled:
    # $variables, #calc and an #include of a file not written yet are
    # printed as written; -writePrecision is OpenFOAM 13's -precision.
    printf '%s\n' 'FoamFile { format ascii; class dictionary; object queryDict; }' 'a 1; b $a;' \
        'c #calc "2*$a";' 'times ( #include "$FOAM_CASE/constant/notYet" );' 'stroke 0.123456789012345;' \
        > "$c/system/queryDict"
    (cd "$c" && for e in b c times; do "${V[@]}" foamDictionary system/queryDict -entry "$e" -value; done \
        && "${V[@]}" foamDictionary system/queryDict -entry times \
        && "${V[@]}" foamDictionary system/queryDict -writePrecision 4 -entry stroke -value) > "$o/noExpand" 2> "$c/log.noExpand"
    # -output <file>: the changed dictionary goes to that file (relative to
    # the case), the input stays as it is, and nothing is printed.
    (cd "$c" && "${V[@]}" foamDictionary system/decomposeParDict -set numberOfSubdomains=4 \
        -output system/decomposeParDict.4 > "$c/log.output.stdout" 2> "$c/log.output")
    { cat "$c/log.output.stdout"; echo "=== decomposeParDict.4"; sed -n '/^FoamFile/,$p' "$c/system/decomposeParDict.4"
      echo "=== decomposeParDict"; sed -n '/^FoamFile/,$p' "$c/system/decomposeParDict"; } > "$o/output"
}
STEPS="decompose setFields foamDictionary rename merge noExpand output"

rm -rf "$WORK/case"
python3 "$HERE/make_foundation_par_allrun_case.py" "$WORK/case"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    steps "$WORK/case" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
steps "$WORK/case" "$WORK/out" || { echo "vela failed"; tail -5 "$WORK/case"/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS"; else echo "FAIL"; fail=1; fi

echo "== must-fail control (setFields box one cell narrower)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation_par_allrun_case.py" "$WORK/control"
sed -i 's/box (2.5 -1 -1) (5.5 1.5 2)/box (2.5 -1 -1) (4.5 1.5 2)/' "$WORK/control/system/setFieldsDict"
steps "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the setFields box"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParAllrun validation: PASS"; else echo "== foundationParAllrun validation: FAIL"; exit 1; fi
