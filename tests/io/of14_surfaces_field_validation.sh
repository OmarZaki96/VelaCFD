#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's `surfaces` field function against stored
# OpenFOAM 14 results: `internalField { type surfaces; defaultValue ...;
# surfaces { ... } }`, where each cylinder, sphere or plane blends the
# field towards its value by the fraction of each cell inside it (cut on
# the mesh edges at the zero level of the points' signed distances), and a
# functionalFixedValue inlet with a surfaces value (fractions of the inlet
# faces inside a cylinder across it).
# The case: a 2-D channel, 30 x 10 cells, laminar incompressibleFluid, the
# starting velocity from a cylinder, a sphere and a plane (in that order,
# each on top of the last), 3 steps of 1 ms, to 1e-9.
# Must-fail control: the same run with the sphere's radius 0.06 for 0.07.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_surfaces_field_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_surfaces_field_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_surfaces_field_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14SurfacesField"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_SURFACES_TOL:-1e-9}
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
    local c=$1 r=0.07
    [ "${2:-}" = control ] && r=0.06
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
    type surfaces;
    defaultValue (1 0 0);
    surfaces
    {
        rod { type cylinder; point1 (0.3 0.1 -1); point2 (0.3 0.1 1); radius 0.053; value (0 0 0); }
        ball { type sphere; centre (0.62 0.083 0.01); radius $r; value (0.2 0.5 0); }
        top { type plane; point (0 0.17 0); normal (0.1 -1 0); value (1.4 0 0); }
    }
}
boundaryField
{
    inlet
    {
        type functionalFixedValue;
        value
        {
            type surfaces;
            defaultValue (1 0 0);
            surfaces { jet { type cylinder; point1 (-0.01 0.07 0); point2 (0.01 0.07 0); radius 0.045; value (2 0.1 0); } }
        }
    }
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
setUp "$WORK/surfaces"
runVela "$WORK/surfaces"
grep -q "OpenFOAM 14 case" "$WORK/surfaces/log.vela" || { echo "FAIL: not read as an OpenFOAM 14 case"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/surfaces/$END" "$r" "$TOL" $NAMES; then echo "PASS surfaces"; else echo "FAIL surfaces"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the sphere"; fail=1
else
    echo "PASS must-fail control (sphere radius 0.06)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 surfaces field function validation: PASS" ||
    { echo "== OpenFOAM 14 surfaces field function validation: FAIL"; exit 1; }
