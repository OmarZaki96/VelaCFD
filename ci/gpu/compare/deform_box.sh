#!/bin/bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# deform_box.sh <case-dir> <N> [steps]: a pimpleFoam case on an N^3 box
# whose bottom wall (piston) oscillates, the mesh following by
# displacementLaplacian with inverseDistance diffusivity (OpenFOAM v1912
# case files; the lid is open). N=100 gives 1M cells. Writes the case
# files only; run blockMesh in it.
set -eo pipefail
c=${1:?usage: deform_box.sh <case-dir> <N> [steps]}; N=${2:?N}; S=${3:-20}
mkdir -p "$c/0" "$c/constant" "$c/system"
hdr() { printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"; }
{ hdr dictionary blockMeshDict; cat <<E
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) ($N $N $N) simpleGrading (1 1 1));
boundary
(
    lid { type patch; faces ((4 5 6 7)); }
    piston { type wall; faces ((0 3 2 1)); }
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
E
} > "$c/system/blockMeshDict"
{ hdr dictionary controlDict; cat <<E
application pimpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $(awk -v s="$S" 'BEGIN{printf "%g", s*1e-3}');
deltaT 0.001;
writeControl timeStep;
writeInterval 100000;
purgeWrite 0;
writeFormat binary;
writePrecision 6;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable true;
adjustTimeStep no;
E
} > "$c/system/controlDict"
{ hdr dictionary fvSchemes; cat <<'E'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
E
} > "$c/system/fvSchemes"
{ hdr dictionary fvSolution; cat <<'E'
solvers
{
    p { solver GAMG; tolerance 0; relTol 0.01; smoother GaussSeidel; }
    pFinal { $p; tolerance 1e-06; relTol 0; }
    "pcorr.*" { $p; tolerance 0.02; relTol 0; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0.1; }
    UFinal { $U; relTol 0; }
    cellDisplacement { solver GAMG; smoother GaussSeidel; tolerance 1e-06; relTol 0; }
    cellDisplacementFinal { $cellDisplacement; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
E
} > "$c/system/fvSolution"
{ hdr dictionary dynamicMeshDict; cat <<'E'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity inverseDistance (piston); }
E
} > "$c/constant/dynamicMeshDict"
{ hdr dictionary transportProperties; echo 'transportModel Newtonian;'; echo 'nu 0.01;'; } > "$c/constant/transportProperties"
{ hdr dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
{ hdr pointVectorField pointDisplacement; cat <<'E'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    piston { type oscillatingDisplacement; amplitude (0 0 0.05); omega 50; value uniform (0 0 0); }
    lid { type fixedValue; value uniform (0 0 0); }
    walls { type slip; }
}
E
} > "$c/0/pointDisplacement"
{ hdr volVectorField U; cat <<'E'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type pressureInletOutletVelocity; value uniform (0 0 0); }
    piston { type movingWallVelocity; value uniform (0 0 0); }
    walls { type slip; }
}
E
} > "$c/0/U"
{ hdr volScalarField p; cat <<'E'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    lid { type fixedValue; value uniform 0; }
    piston { type zeroGradient; }
    walls { type zeroGradient; }
}
E
} > "$c/0/p"
