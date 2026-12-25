#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the surfaces function object's `type interface`
# surface (OpenFOAM v2412 geometricVoF sampledInterface: one polygon per
# interface cell, cut from the reconstructed plane) and the `vtp` surface
# format (v2412's alias of vtk: XML PolyData, binary), with raw output
# alongside (v2412 raw headers: "# x y z  p", "U_x U_y U_z").
# OpenFOAM v1912, which CI installs, has neither, so the cases are compared
# with results that OpenFOAM v2412's interIsoFoam computed for the same
# cases, stored in tests/multiphase/data/interfaceSurface2412/<case>.
#
# Cases: the tilted sloshing water layer of interIsoV2412 (2-D, 32 x 32
# cells, 1 x 1 m closed box, set by v2412's setAlphaField plane through
# (0 0.35 0), 20 steps of 2e-4 s), written every 10 steps:
#   isoSlosh  reconstructionScheme isoAlpha
#   rdfSlosh  reconstructionScheme plicRDF
# At a write time v2412 reconstructs the interface again from the
# end-of-step alpha before cutting the surface; with plicRDF those planes
# are where the next step starts, so the rdfSlosh fields at the end
# (alpha.water, U, p_rgh) are compared too.
# The surface output (vtp and raw at both write times) must agree within
# 1e-8 of the largest reference value (polygons: the same corners in the
# same cyclic order, see compare_interface_surface.py); it agrees to ~1e-10.
# Must-fail control: rdfSlosh with g changed by 1% must FAIL against the
# reference surfaces.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/interface_surface2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "interface_surface2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: interface_surface2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/interfaceSurface2412"
FIELDS="$HERE/../solvers/compare_fields.py"
SURF="$HERE/compare_interface_surface.py"
TOL=${VELA_ISV_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# The v2412 banner: it selects the v2412 forms (vtp, raw headers).
banner() {
    cat <<'B'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
\*---------------------------------------------------------------------------*/
B
}

surfacesFO() {  # name format fields
    cat <<EOF
    $1
    {
        type            surfaces;
        libs            ( geometricVoF sampling );
        writeControl    writeTime;
        surfaceFormat   $2;
        fields          ( $3 );
        interpolationScheme cell;
        surfaces
        {
            freeSurf
            {
                type            interface;
                interpolate     false;
            }
        }
    }
EOF
}

# makeCase dir reconstructionScheme
makeCase() {
    local c=$1 scheme=$2 n=32
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.02) (1 0 0.02) (1 1 0.02) (0 1 0.02));
blocks (hex (0 1 2 3 4 5 6 7) ($n $n 1) simpleGrading (1 1 1));
patches (
    wall walls ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0))
    empty frontAndBack ((0 3 2 1) (4 5 6 7))
);
EOF
    } > "$c/system/blockMeshDict"
    { banner
      header dictionary controlDict
      cat <<EOF
application interIsoFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime 0.004; deltaT 0.0002;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
functions
{
EOF
      surfacesFO surfaces vtp "p U alpha.water"
      surfacesFO surfacesRaw raw "p U"
      echo "}"
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { div(rhoPhi,U) Gauss linearUpwind grad(U); div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.water.*"
    {
        reconstructionScheme $scheme;
        isoFaceTol 1e-8;
        surfCellTol 1e-8;
        nAlphaBounds 3;
        snapTol 1e-12;
        clip true;
        nAlphaSubCycles 1;
        cAlpha 1;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 3;
    nNonOrthogonalCorrectors 0;
    pRefCell 0;
    pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary setAlphaFieldDict
      echo "field alpha.water; type plane; origin (0 0.35 0); normal (-0.25 -1 0);"
    } > "$c/system/setAlphaFieldDict"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { walls { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField alpha.water
      echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }"
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type fixedFluxPressure; value uniform 0; } frontAndBack { type empty; } }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type calculated; value uniform 0; } frontAndBack { type empty; } }"
    } > "$c/0/p"
    { header dictionary transportProperties
      cat <<'EOF'
phases (water air);
water { transportModel Newtonian; nu 1e-06; rho 1000; }
air { transportModel Newtonian; nu 1.48e-05; rho 1; }
sigma 0.07;
EOF
    } > "$c/constant/transportProperties"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary turbulenceProperties
      echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" setAlphaField > log.setAlphaField 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

cases=("isoSlosh isoAlpha" "rdfSlosh plicRDF")
for entry in "${cases[@]}"; do
    read -r name scheme <<<"$entry"
    rm -rf "${WORK:?}/$name"
    makeCase "$WORK/$name" "$scheme"
done

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interIsoFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"
    for entry in "${cases[@]}"; do
        read -r name _ <<<"$entry"
        rm -rf "${WORK:?}/${name}_v2412"
        cp -r "$WORK/$name" "$WORK/${name}_v2412"
        (cd "$WORK/${name}_v2412" && interIsoFoam > log.interIsoFoam 2>&1)
        mkdir -p "$REF/$name"
        cp -r "$WORK/${name}_v2412/postProcessing" "$REF/$name/"
    done
    mkdir -p "$REF/rdfSlosh/0.004"
    for f in alpha.water U p_rgh; do cp "$WORK/rdfSlosh_v2412/0.004/$f" "$REF/rdfSlosh/0.004/"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
vela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (interIsoFoam)" "$1/log.vela" || { echo "$1: vela did not run interIsoFoam"; return 1; }
}

for entry in "${cases[@]}"; do
    read -r name _ <<<"$entry"
    vela "$WORK/$name" || { fail=1; continue; }
    echo "-- $name surfaces"
    if python3 "$SURF" "$WORK/$name/postProcessing" "$REF/$name/postProcessing" "$TOL"; then
        echo "$name surfaces: PASS"
    else
        echo "$name surfaces: FAIL"; fail=1
    fi
done
echo "-- rdfSlosh fields"
if python3 "$FIELDS" "$WORK/rdfSlosh/0.004" "$REF/rdfSlosh/0.004" "$TOL" alpha.water U p_rgh; then
    echo "rdfSlosh fields: PASS"
else
    echo "rdfSlosh fields: FAIL"; fail=1
fi

# must-fail control: g x 1.01 (made from the case files, not from the run)
rm -rf "${WORK:?}/rdfSlosh_control"
makeCase "$WORK/rdfSlosh_control" plicRDF
ctl=$WORK/rdfSlosh_control
sed -i 's/(0 -9.81 0)/(0 -9.9081 0)/' "$ctl/constant/g"
if ! grep -q "(0 -9.9081 0)" "$ctl/constant/g"; then
    echo "must-fail control: the perturbation did not apply"; fail=1
elif ! vela "$ctl"; then
    fail=1
elif python3 "$SURF" "$ctl/postProcessing" "$REF/rdfSlosh/postProcessing" "$TOL" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"; echo "must-fail control (g x 1.01) PASSED: the comparison cannot see it"; fail=1
else
    echo "must-fail control (g x 1.01): FAIL as required"
fi

if [ "$fail" = 0 ]; then
    echo "interface surface (v2412) gate: PASS"
else
    echo "interface surface (v2412) gate: FAIL"; exit 1
fi
