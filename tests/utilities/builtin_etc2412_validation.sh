#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A v2412 case read WITHOUT an OpenFOAM installation (no WM_PROJECT_DIR or
# FOAM_ETC): Vela's built-in copies of the etc/caseDicts files that v2412
# tutorials include must give what v2412 itself reads.
# `vela foamDictionary -expand` against v2412's `foamDictionary -expand`,
# stored gzipped in tests/utilities/data/builtinEtc2412 (CI has no v2412),
# for a controlDict with #includeFunc solverInfo, streamlines, singleGraph,
# probes and scalarTransport(T), and #includeEtc profiling/parallel.cfg and
# runTimePostPro.cfg; a meshQualityDict with #includeEtc
# caseDicts/meshQualityDict; and a snappyHexMeshDict with #includeEtc
# mesh/generation/snappyHexMeshDict.cfg and meshQualityDict.cfg; and a
# foamyHexMeshDict with #includeEtc caseDicts/foamyHexMeshDict.
# An #includeFunc of a template that exists nowhere must stop the read, as
# in v2412 ("Cannot find functionObject file", then a fatal error).
# Must-fail control: the controlDict with one template argument changed
# (streamlines(nLines=7)) must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/builtin_etc2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "builtin_etc2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: builtin_etc2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/builtinEtc2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # object
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n' "$BANNER"
    printf '    location    "system";\n    object      %s;\n}\n\n' "$1"
}

make_case() {  # dir, streamlines call
    local d=$1
    mkdir -p "$d/system"
    { header controlDict
      printf '%s\n' 'application simpleFoam;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'
      cat << B
functions
{
    #includeFunc solverInfo
    #includeFunc $2
    #includeFunc singleGraph
    #includeFunc probes
    #includeFunc scalarTransport(T)
    prof { #includeEtc "caseDicts/profiling/parallel.cfg" }
    img { #includeEtc "caseDicts/postProcessing/visualization/runTimePostPro.cfg" }
}
B
    } > "$d/system/controlDict"
    { header meshQualityDict; echo '#includeEtc "caseDicts/meshQualityDict"'; } > "$d/system/meshQualityDict"
    { header snappyHexMeshDict
      echo '#includeEtc "caseDicts/mesh/generation/snappyHexMeshDict.cfg"'
      echo 'other { #includeEtc "caseDicts/mesh/generation/meshQualityDict.cfg" }'; } > "$d/system/snappyHexMeshDict"
    { header foamyHexMeshDict; echo '#includeEtc "caseDicts/foamyHexMeshDict"'; } > "$d/system/foamyHexMeshDict"
}

expand() {  # case dir, dictionary -> expanded text from FoamFile on
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$1" && foamDictionary -expand "system/$2" 2> /dev/null)
    else
        (cd "$1" && env -u WM_PROJECT_DIR -u FOAM_ETC -u FOAM_INST_DIR "$BUILD/vela" foamDictionary -expand "system/$2" 2> /dev/null)
    fi | sed -n '/^FoamFile/,$p'
}

DICTS="controlDict meshQualityDict snappyHexMeshDict foamyHexMeshDict"
rm -rf "$WORK/case" "$WORK/control"
make_case "$WORK/case" streamlines
make_case "$WORK/control" 'streamlines(nLines=7)'

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    mkdir -p "$REF"
    for f in $DICTS; do expand "$WORK/case" $f | gzip -9n > "$REF/$f.gz"; done
    echo "reference written to $REF"
    exit 0
fi

fail=0
for f in $DICTS; do
    if ! cmp -s <(expand "$WORK/case" $f) <(zcat "$REF/$f.gz"); then
        echo "FAIL: system/$f expands differently from v2412"
        diff <(expand "$WORK/case" $f) <(zcat "$REF/$f.gz") | head -20
        fail=1
    fi
done
[ $fail = 0 ] || exit 1
echo "built-in etc files expand as v2412's"

if cmp -s <(expand "$WORK/control" controlDict) <(zcat "$REF/controlDict.gz"); then
    echo "FAIL: the control (streamlines(nLines=7)) matched the reference"
    exit 1
fi
echo "control differs, as it must"

mkdir -p "$WORK/missing/system"
{ header controlDict; printf 'application simpleFoam;\nfunctions\n{\n    #includeFunc noSuchTemplate\n    a { type x; }\n}\n'; } \
    > "$WORK/missing/system/controlDict"
if (cd "$WORK/missing" && env -u WM_PROJECT_DIR -u FOAM_ETC -u FOAM_INST_DIR "$BUILD/vela" foamDictionary -expand system/controlDict > log.missing 2>&1); then
    echo "FAIL: a missing #includeFunc template was read without an error"
    exit 1
fi
grep -q "cannot find the function-object file" "$WORK/missing/log.missing"
echo "missing template stops the read, as in v2412"
echo "builtin_etc2412_validation.sh: PASS"
