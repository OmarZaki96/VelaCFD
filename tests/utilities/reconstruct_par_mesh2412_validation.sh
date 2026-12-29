#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela reconstructParMesh` on OpenFOAM v2412 cases (v2412's default merge:
# processor patches taken as matched face for face, all meshes added at
# once) against the log and files v2412's reconstructParMesh wrote for the
# same synthetic cases, stored gzipped in
# tests/utilities/data/reconstructParMesh2412 (CI has no v2412). The cases
# are make_decompose_par2412_cases.py's "cyclic" (ASCII, 4 processors,
# cyclics kept on one processor, no face or point zones) and "zones"
# (binary, its cyclics made walls, cellZones, a faceZone, hexRef8 files
# and cellSets), meshed by `vela blockMesh` and
# split by `vela decomposePar`; then reconstructParMesh -constant. And
# "split": "zones" without its extra mesh files, split into its two
# cellZones by `vela splitMeshRegions -cellZones` and decomposed with
# -allRegions; then reconstructParMesh -allRegions -constant.
#
# The log from "Create time" on (the case name masked), every file of
# constant/polyMesh and the processors' *ProcAddressing files (from the
# FoamFile line) must be identical. Must-fail control: one vertex of
# "cyclic" moved by 0.01 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/reconstruct_par_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "reconstruct_par_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reconstruct_par_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/reconstructParMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="cyclic zones split"
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

# ("zones": its cyclics made walls; v2412 crashes on the processorCyclic
# patches its decomposition makes.)
for d in "$WORK/cases/zones" "$WORK/control/zones"; do
    sed -i 's/type cyclic;/type wall;/; s/neighbourPatch [a-z]*;//' "$d/system/blockMeshDict"
    for f in "$d"/0/*; do
        [ -f "$f" ] && sed -i 's|^    left .*|    left { type zeroGradient; }|; s|^    right .*|    right { type zeroGradient; }|' "$f"
    done
done

# ("split": two regions from the cellZones, after the edit above.)
for w in "$WORK/cases" "$WORK/control"; do
    cp -r "$w/zones" "$w/split"
    rm -rf "$w/split/extra" "$w/split/faMesh" "$w/split/system/finite-area"
    echo "-allRegions" > "$w/split/args"
    for r in zoneA zoneB; do mkdir -p "$w/split/system/$r" && cp "$w/split/system/decomposeParDict" "$w/split/system/$r/"; done
    cat > "$w/split/constant.regionProperties" << 'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      regionProperties;
}

regions (fluid (zoneA) solid (zoneB));
EOF
done

RECONSTRUCT=("$BUILD/vela" reconstructParMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && RECONSTRUCT=(reconstructParMesh)

run() {  # case dir
    local args
    read -r -a args < "$1/args" || true
    local all=()
    [ -f "$1/constant.regionProperties" ] && all=(-allRegions)
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -d extra ] || cp -r extra/. constant/polyMesh/; } &&
        { [ ${#all[@]} = 0 ] || { cp constant.regionProperties constant/regionProperties &&
            "$BUILD/vela" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1; }; } &&
        "$BUILD/vela" decomposePar "${args[@]}" > log.decomposePar 2>&1 &&
        "${RECONSTRUCT[@]}" "${all[@]}" -constant > log.reconstructParMesh 2>&1)
}

files() {  # case dir
    (cd "$1" && { find constant/polyMesh constant/zone*/polyMesh processor*/constant/polyMesh \
        processor*/constant/zone*/polyMesh -type f \( -path 'constant/*' -o -name '*ProcAddressing' \) \
        2>/dev/null || true; } |
        LC_ALL=C sort |
        while read -r f; do
            echo "=== $f"
            sed -n '/^FoamFile/,$p' "$f"
        done)
}
logBody() {  # case dir
    sed -n '/^Create time/,$p' "$1/log.reconstructParMesh" | sed "s|\"$(basename "$1")/|\"<case>/|g"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructParMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; tail -n 5 "$d"/log.*; exit 1; }
        logBody "$d" | gzip -9n > "$REF/$c/log.gz"
        files "$d" | gzip -9n > "$REF/$c/files.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the log and files match
    local r=0
    if ! cmp -s <(gunzip -c "$REF/$1/files.gz") <(files "$2"); then
        echo "  files differ:"
        diff <(gunzip -c "$REF/$1/files.gz" | grep -a '^===') <(files "$2" | grep -a '^===') | head -4 || true
        diff -a <(gunzip -c "$REF/$1/files.gz") <(files "$2") | head -6 || true
        r=1
    fi
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody "$2") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -n 3 "$WORK/cases/$c"/log.*; fail=1
    fi
done

if run "$WORK/control/cyclic" && compare cyclic "$WORK/control/cyclic" > /dev/null; then
    echo "control (moved vertex) unexpectedly PASSED"; fail=1
else
    echo "control (moved vertex) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "reconstructParMesh2412 validation PASSED"; else echo "reconstructParMesh2412 validation FAILED"; exit 1; fi
