#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of rhoPimpleAdiabaticFoam with a turbulence model, against
# a real OpenFOAM installation. The case is a small 2-D jet over a wall
# written here: fixedValue inlet, pressureInletOutletVelocity outlet and top
# (inflow and outflow), a noSlip wall with nutUSpaldingWallFunction, and
# SpalartAllmarasDDES (cubeRootVol delta). It starts from a moving uniform
# velocity and runs 10 backward time steps with tight Krylov solves (1e-16).
# The thermophysical properties are the rutlandVortex2D tutorial's.
#
# It checks three rules of rhoPimpleAdiabaticFoam that the inviscid
# rutlandVortex2D gate (adiabatic_validation.sh) does not see:
#   - HbyA is assigned rAU*H, so on pressureInletOutletVelocity patches it
#     takes the directionMixed assignment (tangential reference on inflow);
#   - the application never calls turbulence->validate(), so nut keeps its
#     read values until the first turbulence->correct() (the Spalding wall
#     function iterates from the read wall nut);
#   - DDES's fd sees nuEff = nut + nu of the current thermo.
# nuTilda is convected with linearUpwind: limitedLinear has round-off ties
# in a near-uniform free stream, which no two codes resolve alike.
#
# Must-fail control: the same case with the read wall nut changed from 1e-5
# to 1.01e-5 in the VelaCFD copy (the Spalding iteration starts from it and
# stops within its 1% tolerance); that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/adiabatic_des_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adiabatic_des_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleAdiabaticFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleAdiabaticFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleAdiabaticFoam/rutlandVortex2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoPimpleAdiabaticFoam/rutlandVortex2D"
echo "== OpenFOAM: $(command -v rhoPimpleAdiabaticFoam), work dir: $WORK"

t=0.0001
fields="U p T rho phi nuTilda nut"
c="$WORK/jetDES"
rm -rf "$c" "${c}_vela" "${c}_control"
mkdir -p "$c/0" "$c/constant" "$c/system"
cp "$TUT/constant/thermophysicalProperties" "$c/constant/"

hdr() { printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"; }

{ hdr dictionary blockMeshDict; cat <<'EOF'
convertToMeters 0.01;
vertices
(
    (0 0 0) (20 0 0) (20 6 0) (0 6 0)
    (0 0 1) (20 0 1) (20 6 1) (0 6 1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (40 24 1) simpleGrading (1 4 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    top { type patch; faces ((3 7 6 2)); }
    wall { type wall; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
} > "$c/system/blockMeshDict"

{ hdr dictionary controlDict; cat <<EOF
application rhoPimpleAdiabaticFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $t;
deltaT 1e-05;
writeControl timeStep;
writeInterval 10;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable false;
EOF
} > "$c/system/controlDict"

{ hdr dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default backward 1; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss LUST grad(U);
    div(phi,h) Gauss LUST grad(h);
    div(phi,K) Gauss linear;
    div(phi,nuTilda) Gauss linearUpwind grad(nuTilda);
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
} > "$c/system/fvSchemes"

{ hdr dictionary fvSolution; cat <<'EOF'
solvers
{
    "(p|rho).*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }
    "(U|e|h|nuTilda).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
}
EOF
} > "$c/system/fvSolution"

{ hdr dictionary turbulenceProperties; cat <<'EOF'
simulationType LES;
LES
{
    LESModel SpalartAllmarasDDES;
    turbulence on;
    printCoeffs on;
    delta cubeRootVol;
    cubeRootVolCoeffs { deltaCoeff 1; }
}
EOF
} > "$c/constant/turbulenceProperties"

{ hdr volVectorField U; cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (3 0.4 0);
boundaryField
{
    inlet { type fixedValue; value uniform (20 -1 0); }
    "(outlet|top)" { type pressureInletOutletVelocity; value $internalField; }
    wall { type noSlip; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/U"
{ hdr volScalarField p; cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField
{
    inlet { type zeroGradient; }
    "(outlet|top)" { type fixedValue; value $internalField; }
    wall { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/p"
{ hdr volScalarField T; cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 225.24440406165331;
boundaryField
{
    inlet { type fixedValue; value $internalField; }
    "(outlet|top)" { type inletOutlet; inletValue $internalField; value $internalField; }
    wall { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/T"
{ hdr volScalarField nuTilda; cat <<'EOF'
dimensions [0 2 -1 0 0 0 0];
internalField uniform 3e-05;
boundaryField
{
    inlet { type fixedValue; value uniform 6e-05; }
    "(outlet|top)" { type inletOutlet; inletValue $internalField; value $internalField; }
    wall { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/nuTilda"
{ hdr volScalarField nut; cat <<'EOF'
dimensions [0 2 -1 0 0 0 0];
internalField uniform 1e-05;
boundaryField
{
    "(inlet|outlet|top)" { type calculated; value $internalField; }
    wall { type nutUSpaldingWallFunction; value $internalField; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/nut"

{ hdr volScalarField alphat; cat <<'EOF'
dimensions [1 -1 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    "(inlet|outlet|top)" { type calculated; value $internalField; }
    wall { type compressible::alphatWallFunction; value $internalField; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/alphat"

(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
cp -r "$c" "${c}_vela"
cp -r "$c" "${c}_control"
python3 - "${c}_control/0/nut" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("wall { type nutUSpaldingWallFunction; value $internalField; }",
              "wall { type nutUSpaldingWallFunction; value uniform 1.01e-05; }")
assert "1.01e-05" in s
open(p, "w").write(s)
PY
(cd "$c" && rhoPimpleAdiabaticFoam > log.rhoPimpleAdiabaticFoam 2>&1) ||
    { echo "rhoPimpleAdiabaticFoam failed"; tail "$c/log.rhoPimpleAdiabaticFoam"; exit 1; }

fail=0
v="${c}_vela"
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (rhoPimpleAdiabaticFoam)" "$v/log.vela" || { echo "vela did not run rhoPimpleAdiabaticFoam"; fail=1; }
echo "== jetDES (vela as rhoPimpleAdiabaticFoam, SpalartAllmarasDDES, t = $t)"
python3 "$COMPARE" "$v/$t" "$c/$t" 1e-9 $fields || fail=1
"$BUILD/vela" -strict -case "${c}_control" > "${c}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$COMPARE" "${c}_control/$t" "$c/$t" 1e-9 $fields > "${c}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
    cat "${c}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== rhoPimpleAdiabaticFoam DES validation gate passed"
