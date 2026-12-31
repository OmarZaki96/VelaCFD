#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# smoothSolver natural-order fallback against OpenFOAM v1912: the
# rhoPimpleFoam RAS cavity refined to 80x80 cells (deltaT 0.0025, 40
# steps, Courant number above 1, the tutorial's symGaussSeidel solvers).
# Vela's colour-order Gauss-Seidel diverges on Ux at step 29 (OpenFOAM's
# natural order converges in a few sweeps); the solve is repeated with
# PBiCGStab and DILU and the run ends as OpenFOAM's. The fields at 0.1 are
# compared with the tutorial's loose solver tolerances: U, k and omega at
# 2e-3 of their largest value, p and T at 1e-2 of the largest deviation
# from 1e5 Pa and 300 K (their changes are small: 0.26 Pa, 1.5e-4 K).
#
# Must-fail control: VELA_DIC_SEQUENTIAL_FALLBACK=0 (no fallback), which
# diverges.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/gauss_seidel_fallback_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: gauss_seidel_fallback_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
ref="$WORK/openfoam"
rm -rf "${ref:?}"
cp -r "$TUT/compressible/rhoPimpleFoam/RAS/cavity" "$ref"
chmod -R u+w "$ref"
sed -i -E 's/\(20 20 1\)/(80 80 1)/' "$ref/system/blockMeshDict"
grep -q "(80 80 1)" "$ref/system/blockMeshDict" || { echo "blockMeshDict: cell counts not found"; exit 1; }
foamDictionary -entry functions -remove "$ref/system/controlDict" >/dev/null 2>&1 || true
fd -entry deltaT -set 0.0025 "$ref/system/controlDict"
fd -entry endTime -set 0.1 "$ref/system/controlDict"
fd -entry writeControl -set timeStep "$ref/system/controlDict"
fd -entry writeInterval -set 40 "$ref/system/controlDict"
fd -entry writeFormat -set ascii "$ref/system/controlDict"
fd -entry writePrecision -set 17 "$ref/system/controlDict"
(cd "$ref" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
cp -r "$ref" "$WORK/vela"
cp -r "$ref" "$WORK/control"
(cd "$ref" && rhoPimpleFoam > log.rhoPimpleFoam 2>&1) || { echo "OpenFOAM failed"; tail -20 "$ref/log.rhoPimpleFoam"; exit 1; }
[ -d "$ref/0.1" ] || { echo "OpenFOAM wrote no 0.1"; exit 1; }

fail=0
compare() { # dir
    python3 "$COMPARE" "$1/0.1" "$ref/0.1" 2e-3 U k omega && python3 "$COMPARE" "$1/0.1" "$ref/0.1" 1e-2 p@1e5 T@300
}
if (cd "$WORK/vela" && OMP_NUM_THREADS=1 VELA_NATURAL_DIC=0 "$BUILD/vela" -case . > log.vela 2>&1) && [ -d "$WORK/vela/0.1" ]; then
    if compare "$WORK/vela"; then
        echo "PASS cavity 80x80 against OpenFOAM"
    else
        echo "FAIL cavity 80x80 against OpenFOAM"
        fail=1
    fi
else
    echo "FAIL cavity 80x80: VelaCFD did not finish"
    tail -20 "$WORK/vela/log.vela"
    fail=1
fi

# Must-fail control: without the fallback the colour-order sweeps diverge.
if (cd "$WORK/control" && OMP_NUM_THREADS=1 VELA_NATURAL_DIC=0 VELA_DIC_SEQUENTIAL_FALLBACK=0 "$BUILD/vela" -case . > log.vela 2>&1) &&
    [ -d "$WORK/control/0.1" ] && compare "$WORK/control" > /dev/null 2>&1; then
    echo "FAIL must-fail control (no fallback) matches OpenFOAM"
    fail=1
else
    echo "PASS must-fail control (no fallback) differs"
fi

if [ $fail -ne 0 ]; then
    echo "== Gauss-Seidel fallback validation: FAILED"
    exit 1
fi
echo "== Gauss-Seidel fallback validation: PASS"
