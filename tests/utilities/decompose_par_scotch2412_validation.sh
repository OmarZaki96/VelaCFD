#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela decomposePar` method scotch on OpenFOAM v2412 cases, against the
# cell -> processor lists (constant/cellDecomposition, -cellDist) that v2412's
# decomposePar wrote with the same Scotch library (Ubuntu libscotch 7.0),
# stored in tests/utilities/data/decomposeParScotch2412 (CI has no v2412).
# v2412 was run with SCOTCH_PTHREAD_NUMBER=1: on several Scotch threads its
# split changes from run to run.
# Cases (a 12x10x6 block):
#   plain    5 domains
#   weights  5 domains, scotchCoeffs processorWeights (1 2 1 1 3)
#   tree     8 domains, scotchCoeffs domains (2 2) domainWeights (1 3)
#            (a top level of 2 added in front)
#   cyclic   4 domains, the x faces a cyclic pair (graph links across it)
# Every cellDecomposition must be identical.
# Must-fail control: the cyclic case with the pair as plain patches (no
# links across it) against the cyclic reference must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/decompose_par_scotch2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "decompose_par_scotch2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: decompose_par_scotch2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/decomposeParScotch2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # class, location, object
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$BANNER" "$1"
    printf '    location    "%s";\n    object      %s;\n}\n\n' "$2" "$3"
}

make_case() {  # dir, domains, coeffs text, x-face patch type
    local d=$1
    mkdir -p "$d/system" "$d/0"
    { header dictionary system controlDict
      printf '%s\n' 'application simpleFoam;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'; } > "$d/system/controlDict"
    local xl='left { type patch; faces ((0 4 7 3)); }' xr='right { type patch; faces ((2 6 5 1)); }'
    if [ "$4" = cyclic ]; then
        xl='left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }'
        xr='right { type cyclic; neighbourPatch left; faces ((2 6 5 1)); }'
    fi
    { header dictionary system blockMeshDict
      printf '%s\n' 'vertices ((0 0 0) (1.2 0 0) (1.2 1 0) (0 1 0) (0 0 0.6) (1.2 0 0.6) (1.2 1 0.6) (0 1 0.6));' \
          'blocks (hex (0 1 2 3 4 5 6 7) (12 10 6) simpleGrading (1 1 1));' \
          'boundary (' "$xl" "$xr" \
          'walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 1 5 4) (3 7 6 2)); }' ');'; } > "$d/system/blockMeshDict"
    { header dictionary system decomposeParDict
      printf '%s\n' "numberOfSubdomains $2;" 'method scotch;' "$3"; } > "$d/system/decomposeParDict"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default steadyState; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'; } > "$d/system/fvSchemes"
    header dictionary system fvSolution > "$d/system/fvSolution"
}

setup() {  # name -> case dir
    case $1 in
    plain) make_case "$WORK/$1" 5 '' patch ;;
    weights) make_case "$WORK/$1" 5 'scotchCoeffs { processorWeights (1 2 1 1 3); }' patch ;;
    tree) make_case "$WORK/$1" 8 'scotchCoeffs { domains (2 2); domainWeights (1 3); }' patch ;;
    cyclic) make_case "$WORK/$1" 4 '' cyclic ;;
    control) make_case "$WORK/$1" 4 '' patch ;;
    esac
}

labels() {  # cellDecomposition file -> one label per line
    python3 - "$1" << 'PY'
import re, sys
s = open(sys.argv[1]).read()
s = s[s.find('}', s.find('FoamFile')) + 1:]
m = re.search(r'(\d+)\s*\(', s)
print('\n'.join(s[m.end():s.find(')', m.end())].split()))
PY
}

CASES="plain weights tree cyclic"
if [ -n "$MAKE_REFERENCE" ]; then
    mkdir -p "$REF"
    for c in $CASES; do
        rm -rf "${WORK:?}/$c"
        setup $c
        (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 &&
            SCOTCH_PTHREAD_NUMBER=1 decomposePar -cellDist > log.decomposePar 2>&1)
        labels "$WORK/$c/constant/cellDecomposition" > "$REF/$c"
    done
    echo "reference written to $REF"
    exit 0
fi

fail=0
run_vela() {  # name
    rm -rf "${WORK:?}/$1"
    setup $1
    (cd "$WORK/$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar -cellDist > log.decomposePar 2>&1)
}
for c in $CASES; do
    if ! run_vela $c; then
        echo "FAIL $c: vela failed"; tail -5 "$WORK/$c/log.decomposePar"; fail=1; continue
    fi
    if cmp -s <(labels "$WORK/$c/constant/cellDecomposition") "$REF/$c"; then
        echo "PASS $c ($(wc -l < "$REF/$c") cells)"
    else
        echo "FAIL $c: cellDecomposition differs"; fail=1
    fi
    if grep -q "approximated" "$WORK/$c/log.decomposePar"; then echo "FAIL $c: approximated notice"; fail=1; fi
done

echo "== must-fail control (cyclic pair as plain patches)"
run_vela control
if cmp -s <(labels "$WORK/control/constant/cellDecomposition") "$REF/cyclic"; then
    echo "FAIL must-fail control: no difference"; fail=1
else
    echo "PASS must-fail control"
fi

if [ $fail = 0 ]; then echo "== decomposeParScotch2412 validation: PASS"; else
    echo "== decomposeParScotch2412 validation: FAIL"; exit 1; fi
