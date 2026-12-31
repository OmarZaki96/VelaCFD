#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of cellMDLimited gradients on a decomposed mesh against
# OpenFOAM v2412. cellMDLimited moves each cell's gradient face by face,
# each projection starting from the previous one, so the face order
# matters: OpenFOAM takes the internal faces, then the patches in order,
# with the processor patches last. Vela's processor faces are internal
# faces of its mesh; the limiter walks them where OpenFOAM does.
#
# Case: v2412's pimpleFoam/RAS/TJunction (k-epsilon) with
# `gradSchemes { default cellMDLimited Gauss linear 1; }`, converged Krylov
# solvers, one step, decomposed in 2 (simple, along x: cells next to the
# outlet walls have processor faces). The mesh is v2412's blockMesh output
# (tests/parallel/data/v2412MDLimited/polyMesh; the limiter's face-by-face
# projection is sensitive to last-digit point differences). CI has
# OpenFOAM v1912 only, so the fields are compared with what OpenFOAM v2412
# computed decomposed the same way, stored in
# tests/parallel/data/v2412MDLimited/ref (17 digits). TOL 1e-7 (k matched
# 8e-9 relative; before the fix it was 2.3e-4 off).
#
# Usage: tests/parallel/v2412_md_limited_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_md_limited_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_md_limited_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412MDLimited"
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MDL_TOL:-1e-7}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v mpirun > /dev/null || { echo "mpirun not found"; exit 1; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1

C="$WORK/TJunction"
rm -rf "$C"
cp -r "$DATA/case" "$C"
chmod -R u+w "$C"
printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
    'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' 'simpleCoeffs { n (2 1 1); }' \
    > "$C/system/decomposeParDict"
mkdir -p "$C/constant/polyMesh"
for f in points faces owner neighbour boundary; do gunzip -c "$DATA/polyMesh/$f.gz" > "$C/constant/polyMesh/$f"; done
(cd "$C" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
    "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
    { echo "decomposed vela failed in $C"; tail -20 "$C"/log.*; exit 1; }
mkdir -p "$WORK/ref"
for f in U p k epsilon nut; do gunzip -c "$DATA/ref/$f.gz" > "$WORK/ref/$f"; done
if python3 "$COMPARE" "$C/0.001" "$WORK/ref" "$TOL" U p k epsilon nut; then
    echo "== v2412 cellMDLimited decomposed: matches OpenFOAM v2412"
else
    echo "== v2412 cellMDLimited decomposed: FAILED"
    exit 1
fi
