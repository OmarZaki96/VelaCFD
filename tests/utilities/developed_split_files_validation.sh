#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# decomposePar and reconstructPar on a developed moving-mesh state (time
# 0.1 with polyMesh/points moved, a point field with a uniformFixedValue
# wall, a face velocity Uf that is not oriented and an oriented flux phi,
# OpenFOAM 13: fvFieldSources and a cloud with collision records),
# against the files OpenFOAM v1912, v2412 and 13 wrote for the same cases
# (stored gzipped in tests/utilities/data/developedSplitFiles; CI has
# only v1912, and the stored output keeps the gate quick). Cases from make_developed_split_cases.py. v2412 runs
# decomposePar -allRegions with no regionProperties (the default region).
# Steps: blockMesh, decomposePar -time 0.1, then the serial 0.1 removed
# and reconstructPar -time 0.1. The processors' and the reconstructed
# files (from their FoamFile line on) must be identical.
# Must-fail control: the moved points not written to processor1 must FAIL.
# MAKE_REFERENCE=1912, 2412 or 13, with that OpenFOAM sourced, rewrites that
# tree's reference.
#
# Usage: tests/utilities/developed_split_files_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "developed_split_files_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: developed_split_files_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/developedSplitFiles"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ -n "${MAKE_REFERENCE:-}" ] && V=()

# steps <tree> <case dir> <out dir>
steps() {
    local tr=$1 c=$2 o=$3 ar=
    [ "$tr" = 2412 ] && ar=-allRegions
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/make_developed_split_cases.py" state "$c" "$tr"
    (cd "$c" && "${V[@]}" decomposePar $ar -time 0.1 > log.decompose 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decompose" processor0/0.1 processor1/0.1 processor0/constant \
        processor1/constant
    rm -rf "${c:?}/0.1"
    (cd "$c" && "${V[@]}" reconstructPar $ar -time 0.1 > log.reconstruct 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/reconstruct" 0.1
}
STEPS="decompose reconstruct"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM is not sourced"; exit 1; }
    tr=$MAKE_REFERENCE
    rm -rf "${WORK:?}/ref-$tr" "${REF:?}/$tr"
    python3 "$HERE/make_developed_split_cases.py" case "$WORK/ref-$tr" "$tr"
    steps "$tr" "$WORK/ref-$tr" "$WORK/refout-$tr"
    mkdir -p "$REF/$tr"
    for s in $STEPS; do gzip -9n -c "$WORK/refout-$tr/$s" > "$REF/$tr/$s.gz"; done
    echo "reference written to $REF/$tr"
    exit 0
fi

# (v1912: the words and numbers, as tests/utilities/openfoam_validation.sh
# compares v1912's decomposed trees; v2412 and 13: byte for byte.)
words() { if [ "$1" = 1912 ]; then sed 's/[();]/ & /g' | tr -s ' \n\t' '\n\n\n' | sed '/^$/d'; else cat; fi; }
compare() {  # tree, out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$1/$s.gz" | words "$1") <(words "$1" < "$2/$s"); then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM $1's"; r=1
        fi
    done
    return $r
}

fail=0
for tr in 1912 2412 13; do
    echo "== OpenFOAM $tr"
    rm -rf "${WORK:?}/case-$tr"
    python3 "$HERE/make_developed_split_cases.py" case "$WORK/case-$tr" "$tr"
    steps "$tr" "$WORK/case-$tr" "$WORK/out-$tr" || { echo "vela failed ($tr)"; tail -5 "$WORK/case-$tr"/log.*; exit 1; }
    if compare "$tr" "$WORK/out-$tr"; then echo "PASS $tr"; else echo "FAIL $tr"; fail=1; fi
done

echo "== must-fail control (processor1's moved points removed)"
python3 - "$WORK/out-2412/decompose" "$WORK/control" <<'PY'
import sys
s = open(sys.argv[1]).read().split("=== ")
open(sys.argv[2], "w").write("=== ".join(x for x in s if not x.startswith("processor1/0.1/polyMesh/points")))
PY
if cmp -s <(gunzip -c "$REF/2412/decompose.gz") "$WORK/control"; then
    echo "must-fail control PASSED: the comparison cannot see the moved points"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== developedSplitFiles validation: PASS"; else echo "== developedSplitFiles validation: FAIL"; exit 1; fi
