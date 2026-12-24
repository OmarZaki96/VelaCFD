#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's power function object against stored
# OpenFOAM 13 results: the face powers of the stress, pressure and viscous
# forces (stressUSf, pUSf, tauUSf: tauf = interpolate(nuEff) (nf &
# interpolate(dev2(T(grad(U)))) + snGrad(U)) |Sf|, pIf = interpolate(p) Sf),
# their divergences (extrapolated to the boundary), div(force) & U,
# -grad(p) & U and the differences, written at the start and at every write
# time, and the domain integrals in postProcessing/power/0/power.dat.
# The case: a 2-D lid-driven cavity of 20x20 cells, laminar, 10 steps of
# 0.005 s (incompressibleFluid, tight solver tolerances).
# Must-fail control: the lid moves at 1.001 m/s in the VelaCFD copy.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_power_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_power_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_power_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPower"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_POWER13_TOL:-1e-9}
END=0.05
NAMES="U p stressUSf divStressU divStressDotU stressDDotGradU pUSf divPU gradPU pDivU tauUSf divTauU divTauDotU tauDDotGradU"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir lid-speed
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (2 1 1));
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
solver incompressibleFluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.05;
deltaT 0.005;
writeControl timeStep;
writeInterval 5;
writeFormat ascii;
writePrecision 15;
timeFormat general;
timePrecision 6;
functions
{
    power
    {
        type power;
        libs ("libfieldFunctionObjects.so");
        executeControl writeTime;
        writeControl writeTime;
        log true;
        factor 1e6;
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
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
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    movingWall { type fixedValue; value uniform (%s 0 0); }\n' "$2"
      printf '    fixedWalls { type noSlip; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    movingWall { type zeroGradient; }\n    fixedWalls { type zeroGradient; }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    cp "$WORK/ref/postProcessing/power/0/power.dat" "$REF/power.dat"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

# The table: the same header lines and times, values within TOL.
compareTable() {  # file reference
    python3 - "$1" "$2" "$TOL" <<'EOF'
import sys
a = open(sys.argv[1]).read().splitlines()
b = open(sys.argv[2]).read().splitlines()
tol = float(sys.argv[3])
if len(a) != len(b):
    sys.exit(f"power.dat: {len(a)} lines, reference {len(b)}")
worst = 0.0
for la, lb in zip(a, b):
    if lb.startswith("#"):
        if la != lb:
            sys.exit(f"power.dat header differs:\n  {la}\n  {lb}")
        continue
    x, y = la.split("\t"), lb.split("\t")
    if len(x) != len(y) or x[0] != y[0]:
        sys.exit(f"power.dat row differs:\n  {la}\n  {lb}")
    for u, v in zip(x[1:], y[1:]):
        u, v = float(u), float(v)
        worst = max(worst, abs(u - v) / max(abs(v), 1e-3))
print(f"  power.dat: max relative difference {worst:.3e} (tol {tol:g})")
sys.exit(0 if worst <= tol else 1)
EOF
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/cavity" 1
runVela "$WORK/cavity"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/cavity/$END" "$r" "$TOL" $NAMES &&
    compareTable "$WORK/cavity/postProcessing/power/0/power.dat" "$REF/power.dat"; then
    echo "PASS power cavity"
else
    echo "FAIL power cavity"; fail=1
fi

setUp "$WORK/control" 1.001
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the power fields"; fail=1
else
    echo "PASS must-fail control (lid at 1.001 m/s)"
fi

[ "$fail" = 0 ] && echo "== foundation power function object validation: PASS" ||
    { echo "== foundation power function object validation: FAIL"; exit 1; }
