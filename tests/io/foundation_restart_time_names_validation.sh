#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the time directory names an OpenFOAM 13/14 run writes
# after a restart from a time OpenFOAM named with more digits than
# timePrecision (1.986946 at timePrecision 6). OpenFOAM raises the
# precision once at the start, so that the start time has a directory; at
# each step it raises it again only when the name read back is further than
# max(min(10^-p, 0.1 deltaT), small) from the time, with p the controlDict's
# timePrecision, not the raised one. With deltaT 0.0050003 the names stay at
# 7 digits (1.991946, not 1.9919463).
#
# Case "cavity": a 4x4 lid-driven cavity (incompressibleFluid, laminar)
# restarted from 1.986946, four steps written; the names must be those
# OpenFOAM 13 wrote for the same case (OpenFOAM v1912, which CI installs,
# can't run it, so they are stored here).
#
# Usage: tests/io/foundation_restart_time_names_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_restart_time_names_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: foundation_restart_time_names_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

c="$WORK/cavity"
t0=1.986946
rm -rf "${c:?}"
mkdir -p "$c/system" "$c/constant" "$c/$t0"
{ header dictionary controlDict; cat <<'X'
solver          incompressibleFluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         2.0069472;
deltaT          0.0050003;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
X
} > "$c/system/controlDict"
{ header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (4 4 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ( (3 7 6 2) ); }
    fixedWalls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
);
X
} > "$c/system/blockMeshDict"
{ header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
X
} > "$c/system/fvSchemes"
{ header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-06; relTol 0.05; }
    pFinal { $p; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
} > "$c/system/fvSolution"
{ header dictionary physicalProperties; echo 'viscosityModel constant;'; echo 'nu [0 2 -1 0 0 0 0] 0.01;'; } > "$c/constant/physicalProperties"
{ header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
{ header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
X
} > "$c/$t0/U"
{ header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall { type zeroGradient; }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
X
} > "$c/$t0/p"

(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "cavity: blockMesh failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1 < /dev/null) || { echo "cavity: vela failed (see $c/log.vela)"; exit 1; }
ref="1.986946 1.991946 1.996947 2.001947 2.006947 "
got=$(cd "$c" && ls -d [0-9]* | sort -g | tr '\n' ' ')
echo "   OpenFOAM 13: $ref"
echo "   VelaCFD:     $got"
if [ "$got" != "$ref" ]; then
    echo "cavity: FAILED (time directory names differ from OpenFOAM 13's)"
    exit 1
fi
echo "cavity: passed"
