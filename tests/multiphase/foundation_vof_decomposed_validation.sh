#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 incompressibleVoF case run decomposed
# on 3 processes, against stored OpenFOAM 13 results of the same decomposed
# run:
#  - Crank-Nicolson ddt (ocCoeff 0.9): from the second step the pressure
#    flux correction reads ddtCorrDdt0(U) of the cell across each processor
#    face (the ghost cells);
#  - the interfaceHeight function object (cellPoint) in a decomposed run:
#    each processor samples its part of the line, the processor-shared
#    points take the values of the undecomposed point interpolation.
# The case: a 2-D tank (walls, atmosphere on top), a water layer with a
# tilted column, split in 3 along x (the middle processor has no wall
# at the sides), 10 time steps.
# Must-fail control: ocCoeff 0.9 -> 0.8.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_vof_decomposed_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_decomposed_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_decomposed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFDecomposed"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_VOF_DECOMPOSED_TOL:-1e-9}
END=0.001
NAMES="p_rgh U alpha.water"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1 OMP_NUM_THREADS=1

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal walls top
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir ocCoeff
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.06 0 0) (0.06 0.04 0) (0 0.04 0) (0 0 0.002) (0.06 0 0.002) (0.06 0.04 0.002) (0 0.04 0.002) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 16 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones
{
    layer { type box; box (-1 -1 -1) (1 0.0124 1); values { alpha.water 1; } }
    column { type box; box (-1 -1 -1) (0.0213 0.0291 1); values { alpha.water 1; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 3; method simple; simpleCoeffs { n (3 1 1); }'
    } > "$c/system/decomposeParDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.0001;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
functions
{
    interfaceHeight1
    {
        type interfaceHeight;
        libs ("libfieldFunctionObjects.so");
        alpha alpha.water;
        locations ((0.003 0 0) (0.0301 0 0) (0.0525 0 0));
        writePrecision 15;
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default CrankNicolson $2; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; MULES { nIter 2; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
        'type pressureInletOutletVelocity; value uniform (0 0 0);'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        'type prghTotalPressure; p0 uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type inletOutlet; inletValue uniform 0; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.9
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        decomposePar > log.decomposePar 2>&1 && mpirun -np 3 foamRun -parallel > log.foamRun 2>&1 &&
        reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/postProcessing/interfaceHeight1/0/height.dat" > "$REF/height.dat.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        mpirun -np 3 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

heights() {  # vela file, reference file, tolerance -> 0 when every value agrees
    python3 - "$1" "$2" "$3" <<'EOF'
import sys
rows = [[[float(x) for x in l.split()] for l in open(f) if not l.startswith('#')] for f in sys.argv[1:3]]
tol = float(sys.argv[3])
if len(rows[0]) != len(rows[1]) or not rows[0]:
    print(f"  height.dat: {len(rows[0])} rows, the reference {len(rows[1])}"); sys.exit(1)
worst = 0.0
for a, b in zip(*rows):
    for x, y in zip(a[1:], b[1:]):
        worst = max(worst, abs(x - y))
print(f"  height.dat: {len(rows[0])} rows, max |diff| {worst:.3e}")
sys.exit(0 if worst <= tol else 1)
EOF
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
gunzip -c "$REF/height.dat.gz" > "$WORK/reference/height.dat"
setUp "$WORK/case" 0.9
runVela "$WORK/case"
ok=1
# shellcheck disable=SC2086
python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES || ok=0
heights "$WORK/case/postProcessing/interfaceHeight1/0/height.dat" "$WORK/reference/height.dat" 1e-11 || ok=0
if [ "$ok" = 1 ]; then
    echo "PASS decomposed tank (Crank-Nicolson, interfaceHeight)"
else
    echo "FAIL decomposed tank (Crank-Nicolson, interfaceHeight)"; fail=1
fi

setUp "$WORK/control" 0.8
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see ocCoeff"; fail=1
else
    echo "PASS must-fail control (ocCoeff 0.9 -> 0.8)"
fi

[ "$fail" = 0 ] && echo "== foundation decomposed VoF validation: PASS" ||
    { echo "== foundation decomposed VoF validation: FAIL"; exit 1; }
