#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's coded field functions against stored
# OpenFOAM 14 results: `internalField { type coded; evaluate #{ ... #}; }`
# compiled and evaluated on the cell centres C, and a functionalFixedValue
# inlet whose value is the same coded function, evaluated on the face
# centres. The code uses OpenFOAM 14's named dimensions (velocity(...),
# rate(...)), field functions (pos, component) and a $variable of the
# dictionary, which OpenFOAM expands in the code.
# The case: a 2-D channel, 30 x 10 cells, laminar incompressibleFluid, a
# sheared and swirled starting velocity, 3 steps of 1 ms, to 1e-9.
# Must-fail control: the same run with the variable x0 moved (0.3 for 0.5).
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_coded_field_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_coded_field_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_coded_field_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14CodedField"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_CODED_TOL:-1e-9}
END=0.003
NAMES="U p"

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  14\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [control]
    local c=$1 x0=0.5
    [ "${2:-}" = control ] && x0=0.3
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
vertices ( (0 0 -0.05) (1 0 -0.05) (1 0.2 -0.05) (0 0.2 -0.05) (0 0 0.05) (1 0 0.05) (1 0.2 0.05) (0 0.2 0.05) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((3 7 6 2) (0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<END_OF_DICT
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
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
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
END_OF_DICT
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant;'; echo 'nu 0.01;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<END_OF_DICT
dimensions [velocity];
internalField
{
    type coded;
    x0 $x0;
    evaluate
    #{
        const scalarField x(C.component(vector::X));
        field = velocity(1, 0, 0) + (C ^ rate(0, 0, 2));
        field.primitiveFieldRef() += vector(0, 0.2, 0)*pos(x - \$x0);
    #};
}
boundaryField
{
    inlet { type functionalFixedValue; value { \$internalField; } }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/U"
    { header volScalarField p
      cat <<'END_OF_DICT'
dimensions [kinematicPressure];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $NAMES; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/coded"
runVela "$WORK/coded"
grep -q "OpenFOAM 14 case" "$WORK/coded/log.vela" || { echo "FAIL: not read as an OpenFOAM 14 case"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/coded/$END" "$r" "$TOL" $NAMES; then echo "PASS coded"; else echo "FAIL coded"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the expanded variable"; fail=1
else
    echo "PASS must-fail control (x0 moved)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 coded field function validation: PASS" ||
    { echo "== OpenFOAM 14 coded field function validation: FAIL"; exit 1; }
