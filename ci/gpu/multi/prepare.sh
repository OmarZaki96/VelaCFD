#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Decomposed cases for the multi-GPU check (.github/workflows/gpu-multi.yml),
# built with OpenFOAM's utilities on the CI runner:
#   pitzDaily (simpleFoam, k-epsilon), refined twice (~196k cells), tight
#   solver tolerances, 200 iterations, decomposed in 2 (simple 2 1 1).
# run.sh runs each case with one GPU per processor and on one GPU, and
# compares the fields.
#   prepare.sh <out-dir>
set -eo pipefail
OUT=${1:?usage: prepare.sh <out-dir>}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
source /usr/share/openfoam/etc/bashrc || true
TUT=/usr/share/doc/openfoam-examples/examples
[ -d "$TUT/incompressible/simpleFoam/pitzDaily" ] || TUT=$FOAM_TUTORIALS

c="$OUT/pitzDaily2"
cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
chmod -R u+w "$c"
fd() { foamDictionary "$@" >/dev/null; }
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry endTime -set 200 "$c/system/controlDict"
fd -entry writeInterval -set 200 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
for k in p '"(U|k|epsilon|omega|f|v2)"'; do
    fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 2000 "$c/system/fvSolution"
done
fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution" || true
cat > "$c/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
DICT
(cd "$c" && blockMesh > log.blockMesh && refineMesh -overwrite > log.refine1 && refineMesh -overwrite > log.refine2 &&
    decomposePar > log.decomposePar)
grep -m1 "cells:" "$c/log.refine2" || true
echo "prepared $c"
