#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13/14 createExternalCoupledPatchGeometry <fieldName> against
# what OpenFOAM 13 wrote for the same case, stored in
# tests/utilities/data/of13ExternalCoupledGeometry (CI has no OpenFOAM 13).
# The case (a 4x3x2 block meshed by blockMesh) has two
# externalCoupledTemperature patches of T with different commsDirs, only
# the first with `log true`:
#
#   T  comms/patchPoints and comms/patchFaces ("# Patch: <name>" blocks of
#      both patches, in the first patch's commsDir), the second patch's
#      directory made too, and the log
#   p  a field without externalCoupled patches: the log only
#   U  a missing field: the log only
#
# Files must be identical. Must-fail control: with the cold patch of T
# turned into zeroGradient the comparison must FAIL.
#
# Usage: tests/utilities/external_coupled_geometry13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "external_coupled_geometry13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: external_coupled_geometry13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13ExternalCoupledGeometry"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run <name> [sed script for 0/T]: the case in $WORK/<name>
run() {
    local c="$WORK/$1" f
    rm -rf "${c:?}"
    cp -r "$REF/case" "$c"
    mkdir -p "$c/constant"
    [ -z "${2:-}" ] || sed -i -e "$2" "$c/0/T"
    (cd "$c" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; return 1; }
    for f in T p U; do
        (cd "$c" && "$BUILD/vela" createExternalCoupledPatchGeometry "$f" >log.vela.$f 2>&1) || {
            echo "$1: createExternalCoupledPatchGeometry $f failed"; tail -5 "$c/log.vela.$f"; return 1; }
    done
}

# check <name>: 0 when every file matches the reference
check() {
    local c="$WORK/$1" f bad=0
    for f in patchPoints patchFaces; do
        if [ ! -f "$c/comms/$f" ] || ! cmp -s <(gzip -dc "$REF/$f.gz") "$c/comms/$f"; then
            echo "  $1: comms/$f differs"; bad=1
        fi
    done
    [ -d "$c/elsewhere" ] || { echo "  $1: the second patch's commsDir was not made"; bad=1; }
    for f in T p U; do
        if ! cmp -s "$REF/log.$f" <(sed -n '/^Create mesh/,$p' "$c/log.vela.$f" | sed "s|$c|CASE|"); then
            echo "  $1: log of field $f differs"; bad=1
        fi
    done
    return $bad
}

run main
if check main; then
    echo "PASS createExternalCoupledPatchGeometry (OpenFOAM 13 form)"
else
    echo "FAIL createExternalCoupledPatchGeometry (OpenFOAM 13 form)"; exit 1
fi

run control '/^    cold/,/^    }/c\    cold { type zeroGradient; }'
if check control >/dev/null; then
    echo "FAIL control: the cold patch as zeroGradient still matched"; exit 1
fi
echo "PASS control: the cold patch as zeroGradient fails as it should"
