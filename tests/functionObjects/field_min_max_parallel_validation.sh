#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the fieldMinMax function object in decomposed runs
# against OpenFOAM v1912 (icoFoam -parallel) on the same decomposition.
#
# Case: a laminar lid-driven cavity (0.1 x 0.1 m, 20 x 20 cells, 4 steps of
# 5 ms) on 4 processors, decomposed by hand (method manual): the top row of
# cells on processor 1, the row below it on processor 0 and the rest split
# between processors 2 and 3. The extremes of p and U lie in the top row,
# so processor 0 also sees them through its processor patch: OpenFOAM scans
# processor patches too (their values are the neighbour cells'), reports
# the lowest processor holding the extreme, with the neighbour cell's
# centre as the location and its own face cell, and writes a "processor"
# column after each location. Three fieldMinMax objects: location true in
# magnitude and component mode, and location false.
# The postProcessing files must match (compare_postprocessing.py, 1e-9) and
# the log lines "... in cell N at location (...) on processor P" must be
# the same. Must-fail control: the lid speed 1 -> 1.001.
#
# Usage: tests/functionObjects/field_min_max_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "field_min_max_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: field_min_max_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)

if ! command -v icoFoam > /dev/null || ! command -v mpirun > /dev/null; then
    echo "== fieldMinMaxParallel: SKIPPED (OpenFOAM or mpirun not found)"
    exit 0
fi
if "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== fieldMinMaxParallel: SKIPPED (not an MPI build)"
    exit 0
fi
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

# The Ubuntu v1912 package aborts on controlDict function objects
# (dictionary::digest); see tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

header() {  # class object [location]
    echo "FoamFile { version 2.0; format ascii; class $1; ${3:+location \"$3\"; }object $2; }"
}

writeCase() {  # dir lid-speed
    local c=$1 lid=${2:-1}
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'E'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
E
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'E'
application icoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.005;
writeControl timeStep; writeInterval 4; writeFormat ascii; writePrecision 6;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    minMax { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (p U); location true; mode magnitude; }
    minMaxComponents { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U); location true; mode component; }
    minMaxValues { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (p U); location false; }
}
E
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'E'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
E
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'E'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
E
    } > "$c/system/fvSolution"
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 4; method manual; manualCoeffs { dataFile "cellDecomposition"; }'
    } > "$c/system/decomposeParDict"
    { header dictionary transportProperties constant; echo "nu 0.01;"; } > "$c/constant/transportProperties"
    { header labelList cellDecomposition constant
      echo 400; echo "("
      for ((j = 0; j < 20; ++j)); do
          for ((i = 0; i < 20; ++i)); do
              if ((j == 19)); then echo 1; elif ((j == 18)); then echo 0; elif ((i < 10)); then echo 2; else echo 3; fi
          done
      done
      echo ")"
    } > "$c/constant/cellDecomposition"
    { header volVectorField U 0
      cat <<E
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform ($lid 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
E
    } > "$c/0/U"
    { header volScalarField p 0
      cat <<'E'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall { type zeroGradient; }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
E
    } > "$c/0/p"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1) ||
        { echo "mesh or decomposition failed in $c"; exit 1; }
}

runVela() {  # dir
    (cd "$1" && OMP_NUM_THREADS=1 timeout 600 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

logLines() {  # log -> the located min/max lines
    grep -E "^ +(min|max)\(.*\) = .* on processor [0-9]+$" "$1" || true
}

fail=0
ref=$WORK/openfoam
rm -rf "${ref:?}"
writeCase "$ref"
(cd "$ref" && LD_PRELOAD="$PRELOAD" $MPIRUN -np 4 icoFoam -parallel > log.icoFoam 2>&1 < /dev/null) || { echo "icoFoam failed"; exit 1; }

v=$WORK/vela
rm -rf "${v:?}"
writeCase "$v"
runVela "$v"
echo "== fieldMinMaxParallel (vela -parallel as icoFoam -parallel, 4 processors, manual split)"
python3 "$HERE/compare_postprocessing.py" "$v" "$ref" 1e-9 || fail=1
if [ -z "$(logLines "$ref/log.icoFoam")" ]; then
    echo "  OpenFOAM's log has no located lines"; fail=1
elif diff <(logLines "$ref/log.icoFoam") <(logLines "$v/log.vela") > "$v/log.diff"; then
    echo "  log: $(logLines "$ref/log.icoFoam" | wc -l) located lines identical"
else
    echo "  log: located lines differ"; head -20 "$v/log.diff"; fail=1
fi

ctl=$WORK/control
rm -rf "${ctl:?}"
writeCase "$ctl" 1.001
runVela "$ctl"
if python3 "$HERE/compare_postprocessing.py" "$ctl" "$ref" 1e-9 > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "  must-fail control (lid 1 -> 1.001): NOT detected"; fail=1
else
    echo "  must-fail control (lid 1 -> 1.001): detected (as required)"
fi

[ $fail = 0 ] && echo "fieldMinMaxParallel: all cases passed" || { echo "fieldMinMaxParallel: FAILED"; exit 1; }
