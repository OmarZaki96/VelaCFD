#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's movingMesh solver module (controlDict
# `solver movingMesh;`, the form of the movingMesh/SnakeRiverCanyon
# tutorial): the mesh moved by its motion solver alone, as moveDynamicMesh.
# OpenFOAM 13 differs from v1912 in two places checked here:
#   - inverseDistance motion diffusivity: the wave's cell distances without
#     the near-wall correction, and zeroGradient (cell) values on the
#     boundary faces instead of the wall distance (0 on the listed patches);
#   - cellMotion boundary values: face::average weights the face's triangles
#     by their areas projected on the face's mean normal (v1912: |area|),
#     which differs on warped faces.
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/solvers/data/foundationMovingMesh.
#
# Cases, on a graded box of 10 x 8 x 6 cells whose bottom points are
# projected along z onto a wavy terrain STL (surfaceDisplacement fixedNormal,
# clipped to 2 m per step), the sides slipping (fixedNormalSlip), 3 steps:
#   sbr  displacementSBRStress, quadratic inverseDistance 1(minZ)
#   lap  displacementLaplacian, inverseDistance 1(minZ)
# Must-fail control: sbr with the terrain 1% higher must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/solvers/foundation_moving_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_moving_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_moving_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMovingMesh"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_MOVING_MESH_TOL:-1e-9}
CASES="sbr lap"
END_TIME=3
OUT="cellDisplacement pointDisplacement"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

terrain() {  # file amplitude
    python3 - "$1" "$2" <<'PYEOF'
import math, sys
path, amp = sys.argv[1], float(sys.argv[2])
def z(x, y):
    return amp * (math.sin(x / 17.0) * math.cos(y / 13.0) + 0.3 * math.sin((x + y) / 7.0)) - 1.0
n = 30
xs = [-10 + 120 * i / n for i in range(n + 1)]
ys = [-10 + 100 * j / n for j in range(n + 1)]
with open(path, "w") as f:
    f.write("solid terrain\n")
    for i in range(n):
        for j in range(n):
            p = [(xs[i], ys[j]), (xs[i + 1], ys[j]), (xs[i + 1], ys[j + 1]), (xs[i], ys[j + 1])]
            for tri in ((p[0], p[1], p[2]), (p[0], p[2], p[3])):
                f.write("  facet normal 0 0 1\n    outer loop\n")
                for (x, y) in tri:
                    f.write("      vertex %.12g %.12g %.12g\n" % (x, y, z(x, y)))
                f.write("    endloop\n  endfacet\n")
    f.write("endsolid terrain\n")
PYEOF
}

makeCase() {  # dir case amplitude
    local c=$1 k=$2 amp=$3 solver diff
    case $k in
        sbr) solver=displacementSBRStress; diff="quadratic inverseDistance 1(minZ)" ;;
        lap) solver=displacementLaplacian; diff="inverseDistance 1(minZ)" ;;
    esac
    mkdir -p "$c/0" "$c/constant/geometry" "$c/system"
    terrain "$c/constant/geometry/terrain.stl" "$amp"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (100 0 0) (100 80 0) (0 80 0)
    (0 0 60) (100 0 60) (100 80 60) (0 80 60)
);
blocks ( hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading (3 1 0.5) );
boundary
(
    minX { type patch; faces ((0 4 7 3)); }
    maxX { type patch; faces ((1 2 6 5)); }
    minY { type patch; faces ((0 1 5 4)); }
    maxY { type patch; faces ((3 7 6 2)); }
    minZ { type patch; faces ((0 3 2 1)); }
    maxZ { type patch; faces ((4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver movingMesh;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 1;
writeControl timeStep; writeInterval $END_TIME;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "cellDisplacement.*" { solver PCG; preconditioner DIC; tolerance 1e-30; relTol 0; maxIter 3000; }
}
PIMPLE {}
EOF
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver $solver;
    diffusivity $diff;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement
      cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    maxZ { type fixedValue; value uniform (0 0 0); }
    minZ
    {
        type surfaceDisplacement;
        value uniform (0 0 0);
        velocity (2 2 2);
        geometry { terrain { type triSurface; file "terrain.stl"; } }
        projectMode fixedNormal;
        projectDirection (0 0 1);
        wedgePlane -1;
    }
    minX { type fixedNormalSlip; n (1 0 0); }
    maxX { type fixedNormalSlip; n (1 0 0); }
    minY { type fixedNormalSlip; n (0 1 0); }
    maxY { type fixedNormalSlip; n (0 1 0); }
}
EOF
    } > "$c/0/pointDisplacement"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        g=$WORK/gen-$k
        rm -rf "${g:?}"; makeCase "$g" "$k" 6
        (cd "$g" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
        mkdir -p "$REF/$k"
        for f in $OUT; do gzip -9 -n -c "$g/$END_TIME/$f" > "$REF/$k/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # dir case
    local c=$1 k=$2 r=$WORK/ref-$2 f
    rm -rf "${r:?}"; mkdir -p "$r"
    for f in $OUT; do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$r" "$c/$END_TIME" "$TOL" $OUT
}

fail=0
for k in $CASES; do
    c=$WORK/$k
    rm -rf "${c:?}"; makeCase "$c" "$k" 6
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $k (see $c/log.vela)"; exit 1; }
    if compare "$c" "$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

# Must-fail control: sbr with the terrain 1% higher.
ctl=$WORK/control
rm -rf "${ctl:?}"; makeCase "$ctl" sbr 6.06
(cd "$ctl" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { echo "vela failed for control"; exit 1; }
if compare "$ctl" sbr > "$ctl/compare.log" 2>&1; then
    echo "FAIL control: terrain 1% higher matched"; fail=1
else
    echo "PASS control (differs as required)"
fi

[ $fail = 0 ] && echo "foundationMovingMesh: all cases passed" || { echo "foundationMovingMesh: FAILED"; exit 1; }
