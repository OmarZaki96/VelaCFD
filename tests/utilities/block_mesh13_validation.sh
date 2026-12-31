#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela blockMesh` on OpenFOAM 13 (Foundation) cases against the log and
# polyMesh OpenFOAM 13's blockMesh wrote for the same synthetic cases,
# stored gzipped in tests/utilities/data/blockMesh13 (CI has no OpenFOAM
# 13). The cases come from make_block_mesh13_cases.py: multi-section and
# edge grading, arcs in both forms, polyLine, spline, reversed curved
# edges, cell zones, internal patches, the defaultPatch warning,
# writeOptionalEntries, verbose no, translational and rotational cyclics
# (OpenFOAM 13 computes the transform on the block topology and reorders
# the faces), mapped patches with -region, -mesh and -dict; then blockMesh
# again on "graded" (the "Deleting polyMesh directory" form).
#
# Every polyMesh file from its FoamFile line on and the log from
# "Create time" on (the case path replaced by CASE) must be identical.
# Must-fail control: one vertex of "graded" moved by 1e-6 must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/block_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "block_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: block_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/blockMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="graded curved nodefault quiet cyclicT cyclicR mapped meshes dict projected"
rm -rf "$WORK/cases"
python3 "$HERE/make_block_mesh13_cases.py" "$WORK/cases"

meshDir() {  # case -> polyMesh directory (relative to the case)
    case $1 in
        mapped) echo constant/solid/polyMesh ;;
        meshes) echo constant/meshes/inner/polyMesh ;;
        *) echo constant/polyMesh ;;
    esac
}
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p' | sed "s|$1|CASE|g"; }

CMD=("$BUILD/vela" blockMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=(blockMesh)
run() {  # case dir, log name
    local args=()
    while IFS= read -r -d '' a; do args+=("$a"); done < "$1/args"
    (cd "$1" && "${CMD[@]}" "${args[@]}" > "$2" 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v blockMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" log.blockMesh || { echo "OpenFOAM failed for $c"; exit 1; }
        logBody "$d" < "$d/log.blockMesh" | gzip -9n > "$REF/$c/log.gz"
        for f in "$d/$(meshDir "$c")"/*; do body < "$f" | gzip -9n > "$REF/$c/$(basename "$f").gz"; done
    done
    run "$WORK/cases/graded" log.again
    logBody "$WORK/cases/graded" < "$WORK/cases/graded/log.again" | gzip -9n > "$REF/graded/log.again.gz"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the polyMesh files and the log match
    local r=0 f n
    local dir="$2/$(meshDir "$1")"
    for f in "$REF/$1"/*.gz; do
        n=$(basename "$f" .gz)
        case $n in log|log.again) continue ;; esac
        if [ ! -f "$dir/$n" ]; then echo "  $n missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$f") <(body < "$dir/$n"); then
            echo "  $n differs:"; diff <(gunzip -c "$f") <(body < "$dir/$n") | head -6 || true
            r=1
        fi
    done
    for f in "$dir"/*; do
        [ -f "$REF/$1/$(basename "$f").gz" ] || { echo "  extra file $(basename "$f")"; r=1; }
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2" < "$2/log.blockMesh"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody "$2" < "$2/log.blockMesh") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" log.blockMesh && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/cases/$c/log.blockMesh"; fail=1
    fi
done

if run "$WORK/cases/graded" log.again &&
    cmp -s <(gunzip -c "$REF/graded/log.again.gz") <(logBody "$WORK/cases/graded" < "$WORK/cases/graded/log.again"); then
    echo "PASS graded (second run)"
else
    echo "FAIL graded (second run)"; fail=1
fi

# Must-fail control: one vertex moved by 1e-6.
ctl="$WORK/cases/control"
rm -rf "$ctl"
cp -r "$WORK/cases/graded" "$ctl"
rm -rf "$ctl/constant/polyMesh"
sed -i 's/^    (2.5 1.2 0)$/    (2.500001 1.2 0)/' "$ctl/system/blockMeshDict"
if run "$ctl" log.blockMesh && compare graded "$ctl" > /dev/null; then
    echo "control (moved vertex) unexpectedly PASSED"; fail=1
else
    echo "control (moved vertex) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "blockMesh13 validation PASSED"; else echo "blockMesh13 validation FAILED"; exit 1; fi
