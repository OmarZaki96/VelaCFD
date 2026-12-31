#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's external flux on greyDiffusiveRadiation
# walls (fvDOM: qRadExt, qRadExtDir), against stored v2412 results. No v2412
# tutorial sets them; v1912 has neither entry.
#
# The case (data/v2412FvDomExternalFlux/case) is the hotRadiationRoomFvDOM
# tutorial on a coarse mesh (its block counts cut to 2..8), wall emissivity
# 0.8, radiation solved every iteration, 3 iterations of buoyantSimpleFoam,
# tight linear solvers. The floor has qRadExt 400 without a direction: on
# each face the ray closest to the inward normal carries qRadExt/|dAve|.
# The box has qRadExt 250 with qRadExtDir (1 0.3 2): the ray closest to that
# direction carries it on every face.
# The walls' qr must agree within 1e-9 of its largest magnitude, G within
# 1e-9, T and U within 1e-7.
# Must-fail controls: the floor's qRadExt 404, the box's direction
# (1 0.3 -2), and both entries left out (the v1912 behaviour).
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_fvdom_external_flux_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_fvdom_external_flux_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_fvdom_external_flux_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412FvDomExternalFlux"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
END=3
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && buoyantSimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in qr G T U p_rgh; do gzip -9c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
for f in qr G T U p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$WORK/ref/$f"; done

run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {
    local ok=0
    python3 "$PATCHES" "$1/$END" "$WORK/ref" 1e-9 qr || ok=1
    python3 "$FIELDS" "$1/$END" "$WORK/ref" 1e-9 G || ok=1
    python3 "$FIELDS" "$1/$END" "$WORK/ref" 1e-7 T@300 U || ok=1
    return $ok
}

fail=0
echo "== v2412 fvDOM walls with an external flux, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for f in qr G T U p_rgh; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
control() {
    local ctl="$WORK/control"
    fresh "$ctl"
    cp "$ctl/$3" "$WORK/control.before"
    sed -i "$2" "$ctl/$3"
    if cmp -s "$ctl/$3" "$WORK/control.before"; then
        echo "must-fail control ($1): the edit changed nothing in $3"
        fail=1
        return
    fi
    run "$ctl" || { echo "must-fail control ($1): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($1) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($1): fails as required"
    fi
}
echo "== must-fail controls"
control "floor qRadExt 404" 's/qRadExt         400;/qRadExt         404;/' 0/IDefault
control "box direction (1 0.3 -2)" 's/qRadExtDir      (1 0.3 2);/qRadExtDir      (1 0.3 -2);/' 0/IDefault
control "no external flux" '/qRadExt/d' 0/IDefault

if [ $fail = 0 ]; then
    echo "== v2412 fvDOM external flux validation: PASS"
else
    echo "== v2412 fvDOM external flux validation: FAIL"
    exit 1
fi
