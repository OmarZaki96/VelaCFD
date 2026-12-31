#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's cyclicACMI `scale` (the overlap mask
# scaled in time, cyclicACMIPolyPatch::updateAreas) in interFoam, in the
# form of v2412's multiphase/interFoam/RAS/damBreakLeakage tutorial: a
# baffle across the tank is a cyclicACMI pair whose coded `scale`
# PatchFunction1 is 0 (the pair is closed: tolerance-sized faces) until it
# opens a gap in it (1 on the faces with 0.07 < y < 0.1). Here the gap
# opens after 5.5 ms instead of 0.5 s, and the run takes 12 fixed steps of
# 1 ms (kEpsilon, tight linear solvers). The mesh is the tutorial's after
# OpenFOAM's createBaffles (VelaCFD's createBaffles does not make this
# tutorial's two baffle pairs yet), stored in data/v2412AcmiScale/case with
# the setFields fields. The Ubuntu OpenFOAM v1912 that CI installs has no
# ACMI scale, so the fields are compared with what OpenFOAM v2412 computed
# for the same case, stored gzipped in data/v2412AcmiScale/ref (17 digits).
# Must-fail controls: the gap opening one step later, and never opening,
# must FAIL against the reference.
#
# The reference: OpenFOAM v2412 interFoam on the stored case
# (gunzip the files first).
#
# Usage: tests/multiphase/v2412_acmi_scale_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_acmi_scale_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_acmi_scale_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412AcmiScale"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.012
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

makeCase() {  # <dir> [opening time]
    local c=$1
    rm -rf "${c:?}"
    cp -r "$DATA/case" "$c"
    find "$c" -name '*.gz' -exec gunzip {} +
    if [ -n "${2:-}" ]; then
        sed -i "s/if (tm > 0.0055)/if (tm > $2)/" "$c/constant/polyMesh/boundary"
        grep -q "if (tm > $2)" "$c/constant/polyMesh/boundary"
    fi
}

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in alpha.water U p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # <case dir>
    local ok=0
    python3 "$FIELDS" "$1/$END" "$ref" 1e-9 alpha.water || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-8 U || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-10 p_rgh || ok=1
    return $ok
}

runVela() {  # <case dir>
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
echo "== damBreakLeakage, the cyclicACMI baffle opening after 5.5 ms (interFoam), against stored OpenFOAM v2412 results"
c="$WORK/run"
makeCase "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }
grep -q "Using dynamicCode for scale" "$c/log.vela" || { echo "  the coded scale was not compiled  FAILED"; fail=1; }

# The same on 2 processors (the baffle on one of them): decomposePar must
# accept the time-varying scale, and the reconstructed fields match the
# same reference (OpenFOAM v2412's own 2-processor run agrees with its
# serial run to 1e-12). Skipped where mpirun is missing.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    echo "== the same on 2 processors, reconstructed"
    c="$WORK/parallel"
    makeCase "$c"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); delta 0.001; }' > "$c/system/decomposeParDict"
    if (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1); then
        compare "$c" || { echo "FAILED"; fail=1; }
    else
        echo "decomposed vela failed"; tail -20 "$c"/log.*; fail=1
    fi
fi

control() {  # <label> <opening time>
    local label=$1 c="$WORK/control"
    makeCase "$c" "$2"
    runVela "$c"
    if compare "$c" > /dev/null; then
        echo "  $label: the fields match the reference  FAILED"
        fail=1
    else
        echo "  $label: the fields differ from the reference, as they should"
    fi
}
control "the gap opening one step later" 0.0065
control "the gap never opening" 1

[ $fail -eq 0 ] && echo "v2412 cyclicACMI scale: matches OpenFOAM v2412" ||
    { echo "v2412 cyclicACMI scale: FAILED"; exit 1; }
