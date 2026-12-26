#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's sets function object in decomposed runs
# against what OpenFOAM 13 wrote for the same decomposed case, stored
# gzipped in tests/functionObjects/data/of13SetsDecomposed (CI has no
# OpenFOAM 13).
#
# Case: a laminar lid-driven cavity (0.1 x 0.1 m, 20 x 20 cells, 4 steps of
# 5 ms) on 4 processors (simple 2 x 2), so the middle point is shared by all
# four. Two sets function objects, written at the start time (OpenFOAM 13
# writes every function object there) and at the end:
#   cell       lineCell (a diagonal crossing three processors) and lineFace
#              (a horizontal line crossing two), interpolationScheme cell;
#   cellPoint  the same lines with interpolationScheme cellPoint, whose
#              point values on processor patches sum the weights and
#              values of every processor holding the point.
# Both also hold a lineUniform set of 25 points along the other diagonal:
# its middle point is the corner shared by all four processors, which
# starts its track on the lowest-numbered processor holding it.
# Each track is carried across processor patches, the samples stay on the
# processor that made them and the master writes them sorted by segment and
# distance. The .xy files must hold the same header, rows and blank lines,
# every column within 1e-9 of its largest value.
# Must-fail control: the lid speed 1 -> 1.001.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, decomposePar,
# foamRun, mpirun) rewrites the reference.
#
# Usage: tests/functionObjects/of13_sets_decomposed_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_sets_decomposed_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_sets_decomposed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13SetsDecomposed"
TOL=${VELA_OF13_SETS_PAR_TOL:-1e-9}
END=0.02
FILES=""
for fo in cell cellPoint; do
    for t in 0 $END; do
        for s in diagonal across points; do FILES="$FILES $fo/$t/$s.xy"; done
    done
done

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir lid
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
      cat <<E
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.005;
writeControl timeStep; writeInterval 4; writeFormat ascii; writePrecision 15;
timeFormat general; timePrecision 6; runTimeModifiable false;
E
      cat <<'E'
functions
{
    cell
    {
        type sets; libs ("libsampling.so"); writeControl writeTime;
        interpolationScheme cell; setFormat raw; fields (p U);
        sets
        {
            diagonal { type lineCell; axis distance; start (0.0011 0.0007 0.005); end (0.0987 0.0721 0.005); }
            across { type lineFace; axis x; start (0.0003 0.0634 0.005); end (0.0996 0.0634 0.005); }
            points { type lineUniform; axis distance; start (0.098 0.002 0.005); end (0.002 0.098 0.005); nPoints 25; }
        }
    }
    cellPoint
    {
        $cell;
        interpolationScheme cellPoint;
    }
}
E
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'E'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
E
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'E'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
E
    } > "$c/system/fvSolution"
    { header dictionary decomposeParDict
      echo "numberOfSubdomains 4; method simple; simpleCoeffs { n (2 2 1); }"
    } > "$c/system/decomposeParDict"
    { header dictionary physicalProperties; echo "viscosityModel constant; nu 0.01;"; } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$c/constant/momentumTransport"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { movingWall { type fixedValue; value uniform ($lid 0 0); }"
      echo "fixedWalls { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField p
      echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { movingWall { type zeroGradient; } fixedWalls { type zeroGradient; }"
      echo "frontAndBack { type empty; } }"
    } > "$c/0/p"
}

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun > /dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    c=$WORK/of
    rm -rf "${c:?}"
    writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 foamRun -parallel > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}"
    for f in $FILES; do
        mkdir -p "$REF/$(dirname "$f")"
        gzip -9 -n -c "$c/postProcessing/$f" > "$REF/$f.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

if ! command -v mpirun > /dev/null || "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== of13SetsDecomposed: SKIPPED (mpirun or an MPI build not found)"
    exit 0
fi

compare() {  # case-dir -> 0 when every file agrees
    local rc=0 f
    for f in $FILES; do
        python3 - "$REF/$f.gz" "$1/postProcessing/$f" "$TOL" <<'PY' || rc=1
import gzip, os, sys
ref, new, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
name = "/".join(new.split("/")[-3:])
if not os.path.exists(new):
    print("  %s: missing" % name); sys.exit(1)
a = gzip.open(ref, "rt").read().split("\n")
b = open(new).read().split("\n")
if a[0] != b[0] or len(a) != len(b) or [l.strip() == "" for l in a] != [l.strip() == "" for l in b]:
    print("  %s: header, row count or blank lines differ" % name); sys.exit(1)
ra = [list(map(float, l.split())) for l in a[1:] if l.strip()]
rb = [list(map(float, l.split())) for l in b[1:] if l.strip()]
worst = 0.0
for c in range(len(ra[0])):
    sc = max(abs(r[c]) for r in ra) or 1.0
    worst = max(worst, max(abs(x[c] - y[c]) / sc for x, y in zip(ra, rb)))
print("  %s: %d rows, max column-relative diff %.2e" % (name, len(ra), worst))
sys.exit(0 if worst <= tol else 1)
PY
    done
    return $rc
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 timeout 600 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
c=$WORK/case
rm -rf "${c:?}"
writeCase "$c"
runVela "$c"
if compare "$c"; then echo "PASS decomposed sets"; else echo "FAIL decomposed sets"; fail=1; fi

ctl=$WORK/control
rm -rf "${ctl:?}"
writeCase "$ctl" 1.001
grep -q "uniform (1.001 0 0)" "$ctl/0/U" || { echo "control edit failed"; exit 1; }
runVela "$ctl"
if compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change (lid 1 -> 1.001)"; fail=1
else
    echo "PASS must-fail control (lid 1 -> 1.001)"
fi

[ $fail = 0 ] && echo "of13SetsDecomposed: all cases passed" || { echo "of13SetsDecomposed: FAILED"; exit 1; }
