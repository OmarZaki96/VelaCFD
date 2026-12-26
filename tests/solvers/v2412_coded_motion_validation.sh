#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's coded motion solver (`motionSolver
# coded`, codedPoints0MotionSolver) in `vela moveDynamicMesh`: the v2412
# tutorial mesh/moveDynamicMesh/twistingColumn (a 2 x 2 x 8 column twisted
# by an angle that grows with height and oscillates in time; the code uses
# boundBox, tmp<pointField>::New and localCode). The case has no time
# directory: the run starts from controlDict's startTime as v2412's does.
# Points are compared with stored v2412 points (they agree to the last
# bit); tolerance 1e-12. Must-fail control: the code with 90/10.5 for
# 90/10.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412's environment rewrites the stored
# points (v2412 compiles the code itself).
#
# Usage: tests/solvers/v2412_coded_motion_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_coded_motion_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_coded_motion_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412CodedMotion"
TOL=${VELA_CODED_MOTION_TOL:-1e-12}
TIMES="1 5 20 40"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir period-divisor
    local c=$1 div=${2:-10.0}
    rm -rf "$c"; mkdir -p "$c/constant" "$c/system"
    { header dictionary controlDict
      cat <<EOF
application moveDynamicMesh;
startFrom startTime; startTime 0; stopAt endTime; endTime 40; deltaT 1;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      printf 'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n'
      printf 'divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n'
      printf 'interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n'
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; printf 'PIMPLE {}\n'; } > "$c/system/fvSolution"
    { header dictionary blockMeshDict
      cat <<'EOF'
scale 1;
vertices ((-0.5 -0.5 0) (0.5 -0.5 0) (0.5 0.5 0) (-0.5 0.5 0) (-0.5 -0.5 8) (0.5 -0.5 8) (0.5 0.5 8) (-0.5 0.5 8));
blocks (hex (0 1 2 3 4 5 6 7) (2 2 8) simpleGrading (1 1 1));
boundary
(
    sides { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
    ends { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary dynamicMeshDict
      cat <<EOF
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver coded;
name myMotion;
codeInclude
#{
    #include "transformField.H"
#};
localCode
#{
    tmp<pointField> twistColumn(const scalar& maxRotAngle, const pointField& points)
    {
        auto tnewPoints = tmp<pointField>::New(points);
        auto& newPoints = tnewPoints.ref();
        const boundBox bb(points, true);
        const scalar zMin = bb.min()[vector::Z];
        const scalar zSpan = bb.span()[vector::Z];
        forAll(points, pointI)
        {
            const scalar x = points[pointI].component(0);
            const scalar y = points[pointI].component(1);
            const scalar z = points[pointI].component(2);
            const scalar localAngle = maxRotAngle*(z-zMin)/zSpan;
            const scalar xr = x*cos(localAngle)-y*sin(localAngle);
            const scalar yr = x*sin(localAngle)+y*cos(localAngle);
            newPoints[pointI] = vector(xr, yr, z);
        }
        return tnewPoints;
    }
#};
code
#{
    const Time& tm = mesh().time();
    const pointField& p0 = points0();
    const scalar maxRotAngle =
        constant::mathematical::pi*Foam::sin(degToRad(90.0/$div*tm.value()));
    return twistColumn(maxRotAngle, p0);
#};
EOF
    } > "$c/constant/dynamicMeshDict"
}

run() {  # dir
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$1" && blockMesh > log.blockMesh 2>&1 && moveDynamicMesh > log.run 2>&1)
    else
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run 2>&1)
    fi
}

compare() {  # dir -> the largest difference
    python3 - "$1" "$REF" $TIMES <<'EOF'
import gzip, re, sys
def read(text):
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    n = int(m.group(1))
    vals = re.findall(r'\(([^()]*)\)', body[m.end() - 1:])[:n]
    return [list(map(float, v.split())) for v in vals]
c, ref = sys.argv[1], sys.argv[2]
worst = 0.0
for t in sys.argv[3:]:
    a = read(open(f'{c}/{t}/polyMesh/points').read())
    b = read(gzip.open(f'{ref}/points.{t}.gz', 'rt').read())
    if len(a) != len(b):
        print(f'{t}: {len(a)} points, reference {len(b)}'); sys.exit(1)
    worst = max(worst, max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)))
print(f'{worst:.3e}')
EOF
}

fail=0
c="$WORK/twistingColumn"
setUp "$c"
run "$c" || { echo "FAIL twistingColumn: the run failed"; tail -5 "$c/log.run"; exit 1; }
if [ -n "${MAKE_REFERENCE:-}" ]; then
    mkdir -p "$REF"
    for t in $TIMES; do gzip -9nc "$c/$t/polyMesh/points" > "$REF/points.$t.gz"; done
    echo "wrote $REF"
    exit 0
fi
d=$(compare "$c")
if python3 -c "import sys; sys.exit(0 if float('$d') <= $TOL else 1)"; then
    echo "ok   twistingColumn: points within $d of OpenFOAM v2412"
else
    echo "FAIL twistingColumn: points differ by $d (tolerance $TOL)"; fail=1
fi
c="$WORK/twistingColumn-period"
setUp "$c" 10.5
if run "$c"; then
    d=$(compare "$c")
    if python3 -c "import sys; sys.exit(0 if float('$d') > $TOL else 1)"; then
        echo "ok   twistingColumn-period: the control differs by $d"
    else
        echo "FAIL twistingColumn-period: the control matches the reference ($d)"; fail=1
    fi
else
    echo "ok   twistingColumn-period: the control run fails"
fi
[ $fail = 0 ] && echo "== the coded motion solver matches OpenFOAM v2412"
exit $fail
