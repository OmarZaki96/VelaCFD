#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 planeChannel LES inlets
# (incompressible/pimpleFoam/LES/planeChannel, setups DFM, FSM and DFSEM):
#   - turbulentDigitalFilterInlet (the v2412 IntegralScaleBox rewrite:
#     virtual patch from the inlet bounding box, area-weighted mapping,
#     Gaussian kernels, fsm), with mean and R as mappedFile PatchFunction1s;
#   - turbulentDFSEMInlet in its v2412 form (PatchFunction1 U/R/L, v2412
#     eddy scaling and support, barycentric draw order);
#   - the v2412 vanDriest delta (nearest wall face, no y+ cut-off wave);
#   - turbulentDigitalFilterInlet on a scalar T carried by scalarTransport
#     (DFM: Gaussian, constant R; FSM: exponential, R as a mappedFile).
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed for the same cases, stored in
# tests/solvers/data/turbulentInflow2412/ref (17 digits).
#
# The tutorial's channel is cut to 0.4 x 2 x pi (4 x 32 x 35 cells), 3 steps
# of 2e-3 s with every linear solver converged to 1e-13 or below. Both
# codes seed their generators from time(0), so both run with a small
# LD_PRELOAD shim that fixes time() (built here with cc). Vela runs with
# VELA_NATURAL_DIC=1 so that its smoothing order is OpenFOAM's.
# U, p, nut and T at the last step must agree within 1e-8 of their largest
# reference value.
# Must-fail controls: the DFM case with a v1912 banner (the v1912 digital
# filter reads mean/R as plain values and refuses the mappedFile form), and
# the DFM case with the scalar inlet's R changed (T only).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/turbulent_inflow2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "turbulent_inflow2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: turbulent_inflow2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/turbulentInflow2412"
REF="$DATA/ref"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
T=0.006
VARS="U p nut T"
SETUPS="DFM FSM DFSEM"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
export FIXED_TIME=1700000000

# The time() shim.
cat > "$WORK/fixtime.c" <<'EOC'
#include <stdlib.h>
#include <time.h>
time_t time(time_t* t) {
    const char* e = getenv("FIXED_TIME");
    time_t v = e ? (time_t)atoll(e) : (time_t)1700000000;
    if (t) *t = v;
    return v;
}
EOC
cc -shared -fPIC -O2 -o "$WORK/libfixtime.so" "$WORK/fixtime.c"
SHIM="$WORK/libfixtime.so"

# makeCase dir setup version: the case with the setup's 0/U and a banner.
makeCase() {
    rm -rf "$1"
    cp -r "$DATA/case" "$1"
    mv "$1/0/U.$2" "$1/0/U"
    mv "$1/0/T.$2" "$1/0/T"
    rm -f "$1"/0/U.* "$1"/0/T.*
    if [ "$3" = v1912 ]; then
        find "$1/0" "$1/system" "$1/constant" -maxdepth 1 -type f -exec sed -i 's/Version:  v2412/Version:  v1912/' {} +
    fi
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pisoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    for s in $SETUPS; do
        makeCase "$WORK/ref_$s" "$s" v2412
        (cd "$WORK/ref_$s" && blockMesh > log.blockMesh 2>&1 &&
            LD_PRELOAD="$SHIM" pisoFoam > log.pisoFoam 2>&1) ||
            { tail -30 "$WORK/ref_$s/log.pisoFoam"; exit 1; }
        mkdir -p "$REF/$s"
        for f in $VARS; do gzip -9n -c "$WORK/ref_$s/$T/$f" > "$REF/$s/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir setup version: Vela on the case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$WORK/$1/log.blockMesh"; exit 1; }
    (cd "$WORK/$1" && LD_PRELOAD="$SHIM" VELA_NATURAL_DIC=1 "$BUILD/vela" -case . > log.vela 2>&1)
}

compare() {
    mkdir -p "$WORK/ref/$2"
    local f
    for f in $VARS; do gunzip -c "$REF/$2/$f.gz" > "$WORK/ref/$2/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/$1/$T" "$WORK/ref/$2" "$TOL" $VARS
}

for s in $SETUPS; do
    run "$s" "$s" v2412 || { tail -30 "$WORK/$s/log.vela"; echo "FAIL: turbulentInflow2412 ($s) did not run"; exit 1; }
    echo "== $s, v2412 banner (must PASS)"
    compare "$s" "$s" || { echo "FAIL: turbulentInflow2412 ($s)"; exit 1; }
done

echo "== DFM, v1912 banner (must FAIL)"
if run dfm1912 DFM v1912 && compare dfm1912 DFM; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "== DFM, scalar R 0.36 in place of 0.25 (T must FAIL)"
makeCase "$WORK/dfmR" DFM v2412
sed -i 's/R               0.25;/R               0.36;/' "$WORK/dfmR/0/T"
(cd "$WORK/dfmR" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    LD_PRELOAD="$SHIM" VELA_NATURAL_DIC=1 "$BUILD/vela" -case . > log.vela 2>&1) ||
    { tail -30 "$WORK/dfmR/log.vela"; echo "FAIL: the scalar control did not run"; exit 1; }
if VARS=T compare dfmR DFM; then
    echo "FAIL: the must-fail control (scalar R) passed"
    exit 1
fi
echo "PASS: turbulentInflow2412 (and its must-fail controls failed as they should)"
