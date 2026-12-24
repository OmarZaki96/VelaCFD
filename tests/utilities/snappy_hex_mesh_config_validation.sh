#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMeshConfig` (OpenFOAM 13's snappyHexMeshConfig) against
# the dictionaries and log OpenFOAM 13 wrote for the same synthetic cases,
# stored gzipped in tests/utilities/data/snappyHexMeshConfig (CI has no
# OpenFOAM 13). The cases come from make_shm_config_cases.py: external and
# internal flows, inlet/outlet regions found by name or given by option,
# automatic and explicit cell zones, rotating zones and baffles, OBJ (one
# gzipped), ASCII and binary STL surfaces, -bounds, -nCells, -minDimCells,
# -refineBackground, patch options, refinement boxes/regions/distances,
# layers, explicit features, insidePoints, -region, -surface, -noBackground,
# Cartesian and cylindrical background meshes; then -rm twice.
#
# Every written dictionary from its FoamFile line on and the log from
# "Create time" on must be identical. Must-fail control: the "external"
# stack surface 1e-5 wider (the log's bounding box changes) must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/snappy_hex_mesh_config_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_hex_mesh_config_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: snappy_hex_mesh_config_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/snappyHexMeshConfig"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="external internal regions wallbox cylinder cylfree plain"
rm -rf "$WORK/cases"
python3 "$HERE/make_shm_config_cases.py" "$WORK/cases"

dictsOf() {  # case -> written dictionaries (relative to the case)
    case $1 in
        regions) echo "system/fluid/blockMeshDict system/fluid/snappyHexMeshDict system/fluid/meshQualityDict" ;;
        internal) echo "system/blockMeshDict system/surfaceFeaturesDict system/snappyHexMeshDict system/meshQualityDict" ;;
        plain) echo "system/surfaceFeaturesDict system/snappyHexMeshDict system/meshQualityDict" ;;
        *) echo "system/blockMeshDict system/snappyHexMeshDict system/meshQualityDict" ;;
    esac
}
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }
refName() { echo "$1" | tr '/' '_'; }

# The command: OpenFOAM 13's snappyHexMeshConfig, or vela snappyHexMeshConfig.
CMD=("$BUILD/vela" snappyHexMeshConfig)
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=(snappyHexMeshConfig)
run() {  # case dir: run with the case's options, log to log.config
    local args=()
    while IFS= read -r -d '' a; do args+=("$a"); done < "$1/args"
    (cd "$1" && "${CMD[@]}" "${args[@]}" > log.config 2>&1)
}
runRm() {  # case dir: -rm twice
    (cd "$1" && "${CMD[@]}" -rm > log.rm1 2>&1 && "${CMD[@]}" -rm > log.rm2 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v snappyHexMeshConfig >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        mkdir -p "$REF/$c"
        run "$WORK/cases/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        logBody < "$WORK/cases/$c/log.config" | gzip -9n > "$REF/$c/log.gz"
        for f in $(dictsOf "$c"); do body < "$WORK/cases/$c/$f" | gzip -9n > "$REF/$c/$(refName "$f").gz"; done
    done
    runRm "$WORK/cases/plain"
    for l in log.rm1 log.rm2; do logBody < "$WORK/cases/plain/$l" | gzip -9n > "$REF/plain/$l.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the dictionaries and the log match
    local r=0 f
    for f in $(dictsOf "$1"); do
        if [ ! -f "$2/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$REF/$1/$(refName "$f").gz") <(body < "$2/$f"); then
            echo "  $f differs:"; diff <(gunzip -c "$REF/$1/$(refName "$f").gz") <(body < "$2/$f") | head -6 || true
            r=1
        fi
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.config"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.config") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; cat "$WORK/cases/$c/log.config" | tail -5; fail=1
    fi
done

rmok=1
runRm "$WORK/cases/plain" || rmok=0
for l in log.rm1 log.rm2; do
    cmp -s <(gunzip -c "$REF/plain/$l.gz") <(logBody < "$WORK/cases/plain/$l") || rmok=0
done
if [ $rmok = 1 ] && [ ! -e "$WORK/cases/plain/system/snappyHexMeshDict" ]; then
    echo "PASS plain -rm"
else
    echo "FAIL plain -rm"; fail=1
fi

# Must-fail control: a slightly wider stack surface.
ctl="$WORK/cases/control"
rm -rf "$ctl"
cp -r "$WORK/cases/external" "$ctl"
rm -f "$ctl"/system/*Dict.* "$ctl/system/blockMeshDict" "$ctl/system/snappyHexMeshDict" "$ctl/system/meshQualityDict"
sed -i 's/1\.999723/1.999733/g' "$ctl/constant/geometry/stack.obj"
if run "$ctl" && compare external "$ctl" > /dev/null; then
    echo "control (wider stack) unexpectedly PASSED"; fail=1
else
    echo "control (wider stack) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "snappyHexMeshConfig validation PASSED"; else echo "snappyHexMeshConfig validation FAILED"; exit 1; fi
