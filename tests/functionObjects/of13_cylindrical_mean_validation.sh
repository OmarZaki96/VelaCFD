#!/usr/bin/env bash
# OpenFOAM 13 cylindrical function object of a fieldAverage mean
# (incompressibleFluid/mixerVessel2D's functions): cylindrical(U), its
# fieldAverage, and cylindrical(U)Mean turned back to Cartesian as UMean.
# The mean exists only after fieldAverage's first average, so at the start
# OpenFOAM 13 only warns that cylindrical(U)Mean is missing and runs on;
# VelaCFD used to stop there. A lid-driven box rotating about z, 4 steps,
# compared with stored OpenFOAM 13 fields to 1e-9; must-fail control moves
# the second function object's origin.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/of13_cylindrical_mean_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_cylindrical_mean_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_cylindrical_mean_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13CylindricalMean"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_CYLINDRICAL_MEAN_TOL:-1e-9}
END=0.004
NAMES="U p cylindrical(U) cylindrical(U)Mean UMean"

header() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  13\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [control]
    local c=$1 origin="(0 0 0)"
    [ "${2:-}" = control ] && origin="(0.001 0 0)"
    rm -rf "${c:?}"; mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
vertices ((-0.05 -0.05 0) (0.05 -0.05 0) (0.05 0.05 0) (-0.05 0.05 0)
          (-0.05 -0.05 0.01) (0.05 -0.05 0.01) (0.05 0.05 0.01) (-0.05 0.05 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 1) simpleGrading (1 1 1));
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<END_OF_DICT
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 4; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    cartesianToCylindrical
    {
        type cylindrical; libs ("libfieldFunctionObjects.so");
        origin (0 0 0); axis (0 0 1); field U;
        writeControl writeTime; writeInterval 1;
    }
    #includeFunc fieldAverage(cylindrical(U))
    cylindricalToCartesian
    {
        type cylindrical; libs ("libfieldFunctionObjects.so");
        origin $origin; axis (0 0 1); field cylindrical(U)Mean; toCartesian true; result UMean;
        writeControl writeTime; writeInterval 1;
    }
}
END_OF_DICT
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'END_OF_DICT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
END_OF_DICT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'END_OF_DICT'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
END_OF_DICT
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.001;'; } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'END_OF_DICT'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type fixedValue; value uniform (1 0 0); }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/U"
    { header volScalarField p
      cat <<'END_OF_DICT'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    lid { type zeroGradient; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM 13 sourced"; exit 1; }
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$DATA"
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA"
    exit 0
fi

for f in $NAMES; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then echo "PASS cylindrical mean"; else echo "FAIL cylindrical mean"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the second origin"; fail=1
else
    echo "PASS must-fail control (origin 0 -> 1 mm)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 cylindrical mean validation: PASS" || echo "== OpenFOAM 13 cylindrical mean validation: FAIL"
exit "$fail"
