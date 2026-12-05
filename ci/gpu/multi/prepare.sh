#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Decomposed cases for the multi-GPU check (.github/workflows/gpu-multi.yml),
# built with OpenFOAM's utilities on the CI runner:
#   pitzDaily (simpleFoam, k-epsilon), refined twice (~196k cells), tight
#   solver tolerances, 200 iterations written every 10, decomposed in 2
#   (simple 2 1 1).
# k and epsilon use upwind convection: limitedLinear from the uniform start
# switches between upwind and linear on the round-off sign of a zero
# gradient, which differs with the summation order of a decomposed run (as in
# OpenFOAM), so the runs would differ by ~1e-3 after one iteration.
# The tolerance (1e-10) is one the pressure solve reaches: an unreachable one
# ends every solve at maxIter with a slightly different residual in each run.
#   multiRegionHeater2: the chtMultiRegionFoam tutorial decomposed in 2
#   (all regions), gated on the fields listed in its FIELDS file.
#   pitzDaily_k<k>_np<n>: the tutorial's own solver settings on a finer
#   blockMesh (SIZES, see below), 100 iterations, decomposed for each process count in NPROCS (e.g. "2 4")
#   GPUs, for timing only. Written in binary; the gated case stays ASCII
#   for compare_decomposed.py.
# run.sh runs each case with one GPU per processor and on one GPU, and
# compares the fields where the case has a GATE file.
#   prepare.sh <out-dir>
set -eo pipefail
OUT=${1:?usage: prepare.sh <out-dir>}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
source /usr/share/openfoam/etc/bashrc || true
TUT=/usr/share/doc/openfoam-examples/examples
[ -d "$TUT/incompressible/simpleFoam/pitzDaily" ] || TUT=$FOAM_TUTORIALS

fd() { foamDictionary "$@" >/dev/null; }

# newCase <name> <refinements> <iterations> <writeInterval> [writeFormat]
newCase() {
    c="$OUT/$1"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
    chmod -R u+w "$c"
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    fd -entry writeFormat -set "${5:-ascii}" "$c/system/controlDict"
    fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution" || true
    cat > "$c/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
DICT
    (cd "$c" && blockMesh > log.blockMesh)
    for i in $(seq 1 "$2"); do (cd "$c" && refineMesh -overwrite > "log.refine$i"); done
    grep -m1 "cells:" "$c/log.refine$2" || true
    rm -rf "$c/constant/polyMesh/sets" "$c/0/polyMesh"   # refineMesh's cell sets: not needed
}

newCase pitzDaily2 2 200 10
for k in p '"(U|k|epsilon|omega|f|v2)"'; do
    fd -entry "solvers/$k/tolerance" -set 1e-10 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 2000 "$c/system/fvSolution"
done
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
touch "$c/GATE"
(cd "$c" && decomposePar > log.decomposePar)
echo "prepared $c"

# The refined pipeCyclic tutorial with its cyclicAMI sides cut so that the
# two halves are on different processors (1 2 1): every AMI donor is on the
# other GPU (AmiHalo), with tight tolerances, 10 iterations, gated.
newCase() { rm -rf "$2"; cp -r "$1" "$2"; chmod -R u+w "$2"; rm -rf "$2"/[1-9]* "$2"/log.* "$2"/processor*; }
tight() {
    local c=$1; shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
source "$(dirname "$0")/../../../tests/solvers/cyclic_cases.sh"
c="$OUT/pipeCyclicAMI2"
pipeCase "$c" cyclicAMI refine
cat > "$c/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (1 2 1); delta 0.001; }
DICT
(cd "$c" && decomposePar > log.decomposePar)
touch "$c/GATE"
echo "prepared $c"

# The multiRegionHeater tutorial (chtMultiRegionFoam: two fluids, three
# solids) decomposed in 2 (decomposePar -allRegions), tight tolerances, to
# t = 0.01, gated on every region's fields (FIELDS: region/field).
c="$OUT/multiRegionHeater2"
cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{nut,alphat,epsilon,k,U,p_rgh}; done &&
        for r in bottomWater topAir heater leftSolid rightSolid; do
            changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done
)
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
for r in bottomWater topAir heater leftSolid rightSolid; do
    for k in $(foamDictionary -entry solvers -keywords "$c/system/$r/fvSolution" 2>/dev/null); do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/$r/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/$r/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/$r/fvSolution"
    done
done
# The air's pressure solve stalls between 1e-8 and 1e-9 (p_rgh ~ 1e5 Pa).
for k in p_rgh p_rghFinal; do fd -entry "solvers/$k/tolerance" -set 1e-7 "$c/system/topAir/fvSolution"; done
cat > "$c/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
DICT
for r in bottomWater topAir heater leftSolid rightSolid; do
    [ -d "$c/system/$r" ] && rm -f "$c/system/$r/decomposeParDict" && cp "$c/system/decomposeParDict" "$c/system/$r/"
done
(cd "$c" && decomposePar -allRegions > log.decomposePar)
echo "bottomWater/T bottomWater/U bottomWater/p_rgh topAir/T topAir/U topAir/p_rgh heater/T leftSolid/T rightSolid/T" \
    > "$c/FIELDS"
touch "$c/GATE"
echo "prepared $c"

# Timing cases (no gate): the tutorial mesh with every block's cell counts
# in x and y multiplied by k (12225 k^2 cells: k=9 ~1M, k=16 ~3.1M, k=21
# ~5.4M), decomposed in NPROCS slabs along x. SIZES lists the k values.
NPROCS=${NPROCS:-2}
for k in ${SIZES:-8}; do
  first=1
  for np in $NPROCS; do
    c="$OUT/pitzDaily_k${k}_np${np}"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
    chmod -R u+w "$c"
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry endTime -set 100 "$c/system/controlDict"
    fd -entry writeInterval -set 100 "$c/system/controlDict"
    fd -entry writeFormat -set binary "$c/system/controlDict"   # ~3x smaller to ship
    fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution" || true
    K=$k perl -0pi -e 's/(hex\s*\([^)]*\)\s*)\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)/"$1(".($ENV{K}*$2)." ".($ENV{K}*$3)." $4)"/ge' \
        "$c/system/blockMeshDict"
    cat > "$c/system/decomposeParDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $np;
method simple;
simpleCoeffs { n ($np 1 1); delta 0.001; }
DICT
    (cd "$c" && blockMesh > log.blockMesh && decomposePar > log.decomposePar)
    grep -m1 "nCells:" "$c/log.blockMesh" || true
    # Only the first decomposition of a size keeps the whole mesh (run.sh
    # runs the serial reference once per size): smaller to ship.
    [ $first = 1 ] || rm -rf "$c/constant/polyMesh"
    first=0
    echo "prepared $c"
  done
done
