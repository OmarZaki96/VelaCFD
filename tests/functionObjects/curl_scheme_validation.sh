#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# vorticity, enstrophy and LambVector are built on fvc::curl(U), whose
# gradient takes the "curl(U)" scheme (the default here), not grad(U)'s
# (cellLimited here); Q takes grad(U). A user's steady v2412 duct with an
# MRF rotor zone and a porous filter (simpleFoam, kOmegaSST), 20
# iterations, against OpenFOAM v2412's fields. Vela took grad(U) for all of
# them: vorticity was 1.8 times off near the walls.
#
# Usage: tests/functionObjects/curl_scheme_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "curl_scheme_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: curl_scheme_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA="$BUILD/vela"
HERE=$(cd "$(dirname "$0")" && pwd)
DATA="$HERE/data/curlScheme"
export OMP_NUM_THREADS=1

rm -rf "${WORK:?}/case"
cp -r "$DATA/case" "$WORK/case"
(cd "$WORK/case" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 && "$VELA" > log.run 2>&1)
python3 "$HERE/../solvers/compare_fields.py" "$WORK/case/20" "$DATA/reference" 1e-9 vorticity enstrophy LambVector Q
echo "PASS: vorticity, enstrophy and LambVector take the curl(U) scheme, Q grad(U), as OpenFOAM v2412"
