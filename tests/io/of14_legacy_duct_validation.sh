#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate: OpenFOAM 14's legacy rhoPorousSimpleFoam runs on
# OpenFOAM 14's momentum transport library, which keeps OpenFOAM 13's RAS
# forms for compressible cases too. VelaCFD gave OpenFOAM 14's legacy
# applications v1912's (k 1e-2 off in the duct's wall corner cells, where
# two wall faces meet). The case is OpenFOAM 14's
# legacy/compressible/rhoPorousSimpleFoam/angledDuctImplicit (mesh from its
# shared angledDuct blockMeshDict, one iteration, tight solvers), stored in
# tests/io/data/of14LegacyDuct/case.tar.gz; k and nut are compared with
# what OpenFOAM 14 wrote (stored gzipped) to 1e-9.
# Must-fail control: the inlet turbulence intensity 0.05 -> 0.0505 must
# FAIL the comparison.
#
# Usage: tests/io/of14_legacy_duct_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_legacy_duct_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_legacy_duct_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14LegacyDuct"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_DUCT14_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

mkdir -p "$WORK/ref/1"
for f in k nut; do gunzip -c "$DATA/$f.gz" > "$WORK/ref/1/$f"; done

run() {  # name [intensity] [ipg]
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    [ -n "${2:-}" ] && sed -i "s/intensity       0.05;/intensity       $2;/" "$c/0/k"
    if [ -n "${3:-}" ]; then
        # incompressiblePerfectGas: OpenFOAM 14's thermo library adds the
        # equation of state's own enthalpy term (OpenFOAM 13 form), also
        # under a legacy application.
        sed -i 's/perfectGas;/incompressiblePerfectGas;/' "$c/constant/physicalProperties"
        sed -i 's/^    thermodynamics/    equationOfState { pRef 1e5; }\n    thermodynamics/' "$c/constant/physicalProperties"
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict -solver rhoPorousSimpleFoam > log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
}

run duct
echo "== angledDuctImplicit (OpenFOAM 14, legacy rhoPorousSimpleFoam)"
python3 "$FIELDS" "$WORK/duct/case/1" "$WORK/ref/1" "$TOL" k nut || { echo "FAIL: of14LegacyDuct"; exit 1; }

run ipg "" ipg
echo "== the same with incompressiblePerfectGas"
mkdir -p "$WORK/ref/ipg/1"
gunzip -c "$DATA/incompressiblePerfectGas/T.gz" > "$WORK/ref/ipg/1/T"
python3 "$FIELDS" "$WORK/ipg/case/1" "$WORK/ref/ipg/1" "$TOL" T || { echo "FAIL: of14LegacyDuct incompressiblePerfectGas"; exit 1; }
run control 0.0505
echo "== must-fail control (inlet intensity 0.0505)"
if python3 "$FIELDS" "$WORK/control/case/1" "$WORK/ref/1" "$TOL" k nut; then
    echo "FAIL: the must-fail control passed"; exit 1
fi
echo "PASS: of14LegacyDuct (and its must-fail control failed as it should)"
