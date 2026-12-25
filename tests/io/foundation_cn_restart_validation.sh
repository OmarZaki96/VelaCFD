#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of Crank-Nicolson restarts in OpenFOAM 13/14 cases, both
# ways, against stored OpenFOAM results: the OpenFOAM 14 cavity (kEpsilon),
# movingCone (incompressibleFluid on a moving wedge mesh) and damBreakLaminar
# (incompressibleVoF), and the OpenFOAM 13 cavity, each with CrankNicolson 0.9
# and four steps written at every step.
# OpenFOAM 13/14 write the old-time state under typed names
# ("CrankNicolson:ddt0(U)", "CrankNicolson:ddtCorrDdt0(Uf)",
# "CrankNicolson:meshPhi0", Vc0, alphaPhi.water); v1912 under its own
# (ddt0(U), meshPhiCN_0, V0, alphaPhi0.water).
#  1. Vela restarted from OpenFOAM's step 2 matches OpenFOAM restarted from
#     the same files at step 4.
#  2. The same with the files renamed to the names earlier Vela versions
#     wrote in these cases (still read).
#  3. Vela run from 0 to step 2 writes OpenFOAM's files: the same names (rho
#     and rho_0 of the VoF case aside: written by OpenFOAM, read by neither
#     code, and the moved mesh's polyMesh/tetBasePtIs) with the same values,
#     so that OpenFOAM restarts from them.
# Must-fail control: the restart without its CrankNicolson files.
#
# Usage: tests/io/foundation_cn_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_cn_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_cn_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationCnRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FOUNDATION_CN_RESTART_TOL:-1e-10}
# OpenFOAM's natural-order DILU/DIC and its solvers as written.
export VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # case dir
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$DATA/$1/case.tar.gz" -C "$2"
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

fail=0
for c in cavity14 movingCone14 damBreak14 cavity13; do
    read -r T2 T4 < "$DATA/$c/times"
    read -r -a NAMES < "$DATA/$c/fields"
    W="$WORK/$c"
    rm -rf "${W:?}/reference"
    mkdir -p "$W/reference"
    tar -xzf "$DATA/$c/reference.tar.gz" -C "$W/reference"

    # 1. Vela from OpenFOAM's files.
    setUp "$c" "$W/restart"
    runVela "$W/restart"
    if python3 "$FIELDS" "$W/restart/$T4" "$W/reference" "$TOL" "${NAMES[@]}"; then
        echo "PASS $c: Vela restarted from OpenFOAM's $T2"
    else
        echo "FAIL $c: Vela restarted from OpenFOAM's $T2"; fail=1
    fi

    # 2. The names earlier Vela versions wrote.
    setUp "$c" "$W/oldNames"
    (
        cd "$W/oldNames/$T2"
        for f in CrankNicolson:*; do
            [ -e "$f" ] || continue
            case "$f" in
                CrankNicolson:meshPhi0) mv "$f" meshPhiCN_0 ;;
                *) mv "$f" "${f#CrankNicolson:}" ;;
            esac
        done
        [ ! -e Vc0 ] || mv Vc0 V0
        for f in alphaPhi.*; do [ -e "$f" ] && mv "$f" "alphaPhi0.${f#alphaPhi.}"; done
        ls CrankNicolson:* > /dev/null 2>&1 && { echo "rename failed"; exit 1; }
        true
    )
    runVela "$W/oldNames"
    if python3 "$FIELDS" "$W/oldNames/$T4" "$W/reference" "$TOL" "${NAMES[@]}"; then
        echo "PASS $c: restart from the former Vela names"
    else
        echo "FAIL $c: restart from the former Vela names"; fail=1
    fi

    # 3. Vela's own step-2 files against OpenFOAM's.
    setUp "$c" "$W/write"
    mv "$W/write/$T2" "$W/ofT2"
    rm -rf "${W:?}/ofT2/uniform" "${W:?}/ofT2/rho" "${W:?}/ofT2/rho_0"
    sed -i "s/^endTime .*/endTime $T2;/" "$W/write/system/controlDict"
    runVela "$W/write"
    # (polyMesh/tetBasePtIs: a mesh file OpenFOAM writes with moved points.)
    ofNames=$(cd "$W/ofT2" && find . -type f -not -name tetBasePtIs | sort | tr '\n' ' ')
    vNames=$(cd "$W/write/$T2" && find . -type f -not -path './uniform/*' | sort | tr '\n' ' ')
    if [ "$ofNames" = "$vNames" ]; then
        echo "PASS $c: Vela writes OpenFOAM's files at $T2"
    else
        echo "FAIL $c: files at $T2 differ"
        echo "  OpenFOAM: $ofNames"
        echo "  Vela:     $vNames"
        fail=1
    fi
    fieldNames=$(cd "$W/ofT2" && find . -maxdepth 1 -type f -printf '%f\n' | sort)
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$W/write/$T2" "$W/ofT2" "$TOL" $fieldNames > "$W/write.compare" 2>&1; then
        echo "PASS $c: their values match OpenFOAM's"
    else
        cat "$W/write.compare"
        echo "FAIL $c: values at $T2"; fail=1
    fi
done

# Must-fail control: the moving cone's restart without its CrankNicolson files.
c=movingCone14
read -r T2 T4 < "$DATA/$c/times"
read -r -a NAMES < "$DATA/$c/fields"
setUp "$c" "$WORK/control"
rm -f "$WORK/control/$T2"/CrankNicolson:*
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$T4" "$WORK/$c/reference" "$TOL" "${NAMES[@]}" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (restart without the CrankNicolson files)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 13/14 Crank-Nicolson restart validation: PASS" ||
    { echo "== OpenFOAM 13/14 Crank-Nicolson restart validation: FAIL"; exit 1; }
