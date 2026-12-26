#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 14's decomposePar forms of pressureInletOutletVelocity (case from
# make_of14_decompose_forms_case.py), against what OpenFOAM 14 wrote for the
# same case, stored gzipped in tests/utilities/data/of14DecomposeForms (CI
# has no OpenFOAM 14):
#   - without a value the patch is evaluated (OpenFOAM 13 requires one):
#     inflow faces take the tangential part of tangentialVelocity and keep
#     the internal normal velocity, outflow faces the internal velocity
#   - tangentialVelocity is written, zero by default, without its normal
#     part, before the value
# The processor U files (after the banner) must be identical. Must-fail
# control: the internal x velocity reversed (inflow and outflow faces
# swapped) must FAIL. Refusal check: the same case with an OpenFOAM 13
# banner must refuse the missing value.
#
# Usage: tests/utilities/of14_decompose_forms_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_decompose_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_decompose_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14DecomposeForms"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

run() {  # run <name> [flip]
    local c="$WORK/$1"
    rm -rf "${c:?}"
    python3 "$HERE/make_of14_decompose_forms_case.py" "$c" ${2:+flip}
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1)
}
same() {  # same <name>: 0 when both processor U files match the reference
    local k
    for k in 0 1; do
        cmp -s <(gzip -dc "$REF/processor$k/U.gz" | sed -n '/^FoamFile/,$p') \
            <(sed -n '/^FoamFile/,$p' "$WORK/$1/processor$k/0/U") || return 1
    done
}

fail=0
run case
if same case; then echo "ok   decomposed pressureInletOutletVelocity forms"; else
    echo "FAIL decomposed pressureInletOutletVelocity forms"
    diff <(gzip -dc "$REF/processor0/U.gz" | sed -n '/^FoamFile/,$p') <(sed -n '/^FoamFile/,$p' "$WORK/case/processor0/0/U") | head -20 || true
    fail=1
fi

run control flip
if same control; then echo "FAIL control: reversed internal velocity still matches"; fail=1; else
    echo "ok   control: reversed internal velocity differs (must-fail)"
fi

c="$WORK/of13"
rm -rf "${c:?}"
python3 "$HERE/make_of14_decompose_forms_case.py" "$c"
find "$c" -type f -exec sed -i 's/Version:  14/Version:  13/' {} +
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
if (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1); then
    echo "FAIL OpenFOAM 13 case without a value was not refused"; fail=1
elif grep -q "pressureInletOutletVelocity without a value" "$c/log.decomposePar"; then
    echo "ok   OpenFOAM 13 case without a value refused"
else
    echo "FAIL OpenFOAM 13 case: unexpected error"; tail -3 "$c/log.decomposePar"; fail=1
fi
exit $fail
