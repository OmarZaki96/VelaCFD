#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's volumeBlockage and volumeSource fvModels
# in incompressibleFluid against stored OpenFOAM 13 results (OpenFOAM v1912,
# which CI installs, has neither):
#   volumeBlockage  a fraction alpha (constant/alpha.volume) of each cell is
#                   blocked: U takes - div(interpolate(A/B) phi, U), other
#                   fields - A/B div(phi, psi) + laplacian(nuEff, psi)
#                   - 1/B laplacian(B nuEff, psi), B = 1 - alpha;
#   volumeSource    1e-5 m3/s into the cells around a point: the pressure
#                   equation's continuity source, and U and the tracer at
#                   their `sources` values (uniformFixedValue (0 0 0), 1).
# A laminar 2-D channel, 0.2 x 0.05 m (40 x 10 cells), 1 m/s inlet, with a
# blockage bump of up to alpha = 0.4 over the lower half, and a passive
# tracer (the scalarTransport function object with OpenFOAM 13's
# `diffusivity viscosity`, which also takes the case's fvModels and writes
# its field after it executes). Eight steps of 0.5 ms: U, p and the tracer
# (OpenFOAM 13 sets the ddtCorr coupling coefficient to zero on every
# non-coupled patch, which the zero-gradient outlet tests).
# Must-fail control: the blockage up to alpha = 0.41.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_volume_blockage_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_volume_blockage_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_volume_blockage_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVolumeBlockage"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BLOCKAGE_TOL:-1e-9}
END=0.004
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal patches...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      printf '    %s\n' "$@"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$f"
}

setUp() {  # dir peak-alpha
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ((0 0 0) (0.2 0 0) (0.2 0.05 0) (0 0.05 0) (0 0 0.01) (0.2 0 0.01) (0.2 0.05 0.01) (0 0.05 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.0005;
writeControl timeStep; writeInterval 8;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      cat <<'EOF'
tracer
{
    type scalarTransport; libs ("libsolverFunctionObjects.so");
    field tracer; diffusivity viscosity; alphal 1; alphat 1; writeControl writeTime;
}
EOF
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,tracer) Gauss linearUpwind grad(tracer);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|tracer).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-4;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary fvModels
      cat <<'EOF'
blockage { type volumeBlockage; volumePhase volume; }
source
{
    type volumeSource;
    cellZone { type containsPoints; points ((0.0612 0.0376 0.005)); }
    volumetricFlowRate 1e-5;
}
EOF
    } > "$c/constant/fvModels"
    # alpha.volume: a bump over 0.04 < x < 0.16 in the lower half (cell
    # centres of the 40 x 10 block, x fastest).
    python3 - "$c/constant/alpha.volume" "$2" <<'PY'
import math, sys
peak = float(sys.argv[2])
v = []
for j in range(10):
    for i in range(40):
        x, y = (i + 0.5) * 0.005, (j + 0.5) * 0.005
        a = peak * math.sin(math.pi * (x - 0.04) / 0.12) ** 2 if 0.04 < x < 0.16 and y < 0.025 else 0.0
        v.append(a * (1 - y / 0.025) if a else 0.0)
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class volScalarField; location constant; object alpha.volume; }\n")
    f.write("dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n%d\n(\n" % len(v))
    f.write("\n".join(repr(a) for a in v))
    f.write("\n);\nboundaryField\n{\n    \"(inlet|outlet|walls)\" { type zeroGradient; }\n"
            "    frontAndBack { type empty; }\n}\n")
PY
    local src
    src='sources { source { type uniformFixedValue; uniformValue (0 0 0); } }'
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' \
        'inlet { type fixedValue; value uniform (1 0 0); }' 'outlet { type zeroGradient; }' 'walls { type noSlip; }'
    echo "$src" >> "$c/0/U"
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' \
        '"(inlet|walls)" { type zeroGradient; }' 'outlet { type fixedValue; value uniform 0; }'
    field "$c/0/tracer" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' \
        'inlet { type fixedValue; value uniform 0; }' '"(outlet|walls)" { type zeroGradient; }'
    echo 'sources { source { type uniformFixedValue; uniformValue 1; } }' >> "$c/0/tracer"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.4
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in U p tracer; do gzip -9 -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in U p tracer; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
setUp "$WORK/case" 0.4
runVela "$WORK/case"
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" U p tracer; then
    echo "PASS volumeBlockage + volumeSource"
else
    echo "FAIL volumeBlockage + volumeSource"; fail=1
fi

setUp "$WORK/control" 0.41
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" U p tracer > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the blockage"; fail=1
else
    echo "PASS must-fail control (peak alpha 0.4 -> 0.41)"
fi

[ "$fail" = 0 ] && echo "== foundation volume blockage validation: PASS" || { echo "== foundation volume blockage validation: FAIL"; exit 1; }
