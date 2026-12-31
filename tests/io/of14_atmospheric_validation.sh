#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's atmospheric boundary layer against stored
# OpenFOAM 14 results: constant/atmosphericBoundaryLayerProperties (flowDir,
# zDir, Uref, Zref, z0, zGround, Ulower/kLower/epsilonLower), the
# atmosphericBoundaryLayerVelocity, ...TurbulentKineticEnergy and
# ...TurbulentEpsilon field functions as internal fields and as inlet
# conditions (inletOutlet with the layer's profile), and
# nutAtmosphericBoundaryLayerWallFunction (the layer's z0) on the ground.
# The case: a 2-D vertical slice, 40 x 16 cells, 400 m long and 100 m high,
# the ground at z = 2 (zGround) above the bottom wall; incompressibleFluid,
# kEpsilon, steady, 3 iterations, linear and upwind schemes, to 1e-9.
# Must-fail control: the same run with z0 0.2 for 0.1.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_atmospheric_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_atmospheric_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_atmospheric_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14Atmospheric"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_ABL_TOL:-1e-9}
END=3
NAMES="U p k epsilon nut"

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
    local c=$1 z0=0.1
    [ "${2:-}" = control ] && z0=0.2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
vertices ( (0 -5 0) (400 -5 0) (400 5 0) (0 5 0) (0 -5 100) (400 -5 100) (400 5 100) (0 5 100) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 1 16) simpleGrading (1 1 4) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    top { type patch; faces ((4 5 6 7)); }
    terrain { type wall; faces ((0 3 2 1)); }
    frontAndBack { type empty; faces ((0 1 5 4) (3 7 6 2)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<END_OF_DICT
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
END_OF_DICT
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'END_OF_DICT'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
END_OF_DICT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'END_OF_DICT'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
END_OF_DICT
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant;'; echo 'nu 1.5e-05;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType RAS;'; echo 'RAS { model kEpsilon; }'; } \
        > "$c/constant/momentumTransport"
    { header dictionary atmosphericBoundaryLayerProperties
      cat <<END_OF_DICT
flowDir (1 0 0);
zDir (0 0 1);
Uref 8;
Zref 30;
z0 constant $z0;
zGround constant 2;
Ulower 0.5;
kLower 0.2;
epsilonLower 0.01;
END_OF_DICT
    } > "$c/constant/atmosphericBoundaryLayerProperties"
    local libs='libs ("libatmosphericModels.so");'
    { header volVectorField U
      cat <<END_OF_DICT
dimensions [velocity];
internalField { type atmosphericBoundaryLayerVelocity; $libs }
boundaryField
{
    inlet { type atmosphericBoundaryLayerVelocity; $libs }
    outlet { type atmosphericBoundaryLayerVelocity; $libs }
    top { type slip; }
    terrain { type noSlip; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/U"
    { header volScalarField k
      cat <<END_OF_DICT
dimensions [turbulentKineticEnergy];
internalField { type atmosphericBoundaryLayerTurbulentKineticEnergy; $libs }
boundaryField
{
    inlet { type atmosphericBoundaryLayerTurbulentKineticEnergy; $libs }
    outlet { type inletOutlet; inletValue uniform 0.5; value uniform 0.5; }
    top { type slip; }
    terrain { type kqRWallFunction; value uniform 0.5; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/k"
    { header volScalarField epsilon
      cat <<END_OF_DICT
dimensions [turbulentEpsilon];
internalField { type atmosphericBoundaryLayerTurbulentEpsilon; $libs }
boundaryField
{
    inlet { type atmosphericBoundaryLayerTurbulentEpsilon; $libs }
    outlet { type zeroGradient; }
    top { type slip; }
    terrain { type epsilonWallFunction; value uniform 0.01; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/epsilon"
    { header volScalarField nut
      cat <<END_OF_DICT
dimensions [turbulentViscosity];
internalField uniform 0;
boundaryField
{
    inlet { type calculated; value uniform 0; }
    outlet { type calculated; value uniform 0; }
    top { type calculated; value uniform 0; }
    terrain { type nutAtmosphericBoundaryLayerWallFunction; $libs value uniform 0; }
    frontAndBack { type empty; }
}
END_OF_DICT
    } > "$c/0/nut"
    { header volScalarField p
      cat <<'END_OF_DICT'
dimensions [kinematicPressure];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    top { type slip; }
    terrain { type zeroGradient; }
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
setUp "$WORK/abl"
runVela "$WORK/abl"
grep -q "OpenFOAM 14 case" "$WORK/abl/log.vela" || { echo "FAIL: not read as an OpenFOAM 14 case"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/abl/$END" "$r" "$TOL" $NAMES; then echo "PASS abl"; else echo "FAIL abl"; fail=1; fi

# The wall function given for the wall group (OpenFOAM 14's stackPlume
# writes 0/nut as ".*" calculated plus `wall { ... }`): the same answer.
setUp "$WORK/group"
python3 - "$WORK/group/0/nut" <<'PY_END'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = re.sub(r"boundaryField\s*\{.*\}", """boundaryField
{
    ".*" { type calculated; value uniform 0; }
    wall { type nutAtmosphericBoundaryLayerWallFunction; libs ("libatmosphericModels.so"); value uniform 0; }
    frontAndBack { type empty; }
}""", s, flags=re.S)
open(p, "w").write(s)
PY_END
runVela "$WORK/group"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/group/$END" "$r" "$TOL" $NAMES; then echo "PASS group"; else echo "FAIL group"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the roughness length"; fail=1
else
    echo "PASS must-fail control (z0 0.2 for 0.1)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 atmospheric boundary layer validation: PASS" ||
    { echo "== OpenFOAM 14 atmospheric boundary layer validation: FAIL"; exit 1; }
