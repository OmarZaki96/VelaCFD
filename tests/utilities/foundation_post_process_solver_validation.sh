#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela foamPostProcess -solver <module> -func ...` in an OpenFOAM 13 case
# (roomResidenceTime's Allrun step): the function objects run with the
# solver module's fields (the flux the module computes from U, the laminar
# viscosity), once per selected time (OpenFOAM 13's executeAtStart does
# not apply to -postProcess). The case is
# make_foundation_post_process_solver_case.py; age(diffusion=true) on time
# 0. The age field and the log's first age solve, corrector count and age
# range must equal OpenFOAM 13's
# (stored gzipped in tests/utilities/data/foundationPostProcessSolver; CI
# has no OpenFOAM 13) to 1e-9, with OpenFOAM's natural-order DILU
# (VELA_NATURAL_DIC=1).
# Must-fail control: the case with the inlet speed 1.001 must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_post_process_solver_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_post_process_solver_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_post_process_solver_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPostProcessSolver"
MAKE="$HERE/make_foundation_post_process_solver_case.py"
FIELDS="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_NATURAL_DIC=1

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # dir speed
    rm -rf "$1"
    python3 "$MAKE" "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "${CMD[@]}" foamPostProcess -solver incompressibleFluid -time 0 -func "age(diffusion=true)" > log.age 2>&1)
}
# The solver lines: the first solve (later residuals are round-off), the
# corrector count and the age range.
solverLines() {
    grep -m1 -E "^[A-Za-z]+: +Solving for age" "$1" | sed 's/, Final residual.*//'
    grep -E "^Field age converged|^Min/max age" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamPostProcess >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    run "$WORK/ref" 1
    rm -rf "${REF:?}"; mkdir -p "$REF/0"
    gzip -9n -c "$WORK/ref/0/age" > "$REF/0/age.gz"
    solverLines "$WORK/ref/log.age" | gzip -9n > "$REF/log.gz"
    echo "reference written to $REF"
    exit 0
fi

unpackRef() {
    rm -rf "$WORK/refcase"; mkdir -p "$WORK/refcase/0"
    gunzip -c "$REF/0/age.gz" > "$WORK/refcase/0/age"
}
compare() {  # case -> 0 when it matches
    python3 "$FIELDS" "$WORK/refcase/0" "$1/0" 1e-9 age > "$1/compare.log" 2>&1 || return 1
    cmp -s <(gunzip -c "$REF/log.gz") <(solverLines "$1/log.age")
}

unpackRef
fail=0
run "$WORK/case" 1 || { echo "vela failed"; tail -5 "$WORK/case/log.age"; exit 1; }
if compare "$WORK/case"; then echo "PASS age (foamPostProcess -solver)"; else
    echo "FAIL age (foamPostProcess -solver)"; cat "$WORK/case/compare.log"; diff <(gunzip -c "$REF/log.gz") <(solverLines "$WORK/case/log.age") || true; fail=1; fi

echo "== must-fail control (inlet speed 1.001)"
run "$WORK/control" 1.001 || true
if compare "$WORK/control"; then echo "must-fail control PASSED: the comparison cannot see the flux"; fail=1; else
    echo "PASS must-fail control"; fi

if [ "$fail" = 0 ]; then echo "== foundationPostProcessSolver validation: PASS"; else
    echo "== foundationPostProcessSolver validation: FAIL"; exit 1; fi
