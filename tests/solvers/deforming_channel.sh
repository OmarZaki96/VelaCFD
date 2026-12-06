#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# deformingChannel <dst>: writes a 2-D channel case (1 x 0.1 m, 40 x 16
# cells, inlet 1 m/s, nu 1e-4) whose top wall moves down at 0.05 m/s, the
# points moved by displacementLaplacian (uniform diffusivity), 20 steps of
# 1e-3, and runs blockMesh. Sourced by the validation scripts.
deformingChannel() {  # dst
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
    cat > "$c/system/blockMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.01) (1 0 0.01) (1 0.1 0.01) (0 0.1 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (40 16 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type wall; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    cat > "$c/system/controlDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.001;
writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 6;
EOF2
    cat > "$c/system/fvSchemes" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
    "cellDisplacement(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF2
    cat > "$c/constant/transportProperties" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu [0 2 -1 0 0 0 0] 1e-4;
EOF2
    cat > "$c/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs (fvMotionSolvers);
motionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }
EOF2
    cat > "$c/0/U" <<'EOF2'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (1 0 0);
boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }
 bottom { type noSlip; } top { type movingWallVelocity; value uniform (0 0 0); } frontAndBack { type empty; } }
EOF2
    cat > "$c/0/p" <<'EOF2'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }
 bottom { type zeroGradient; } top { type zeroGradient; } frontAndBack { type empty; } }
EOF2
    cat > "$c/0/pointDisplacement" <<'EOF2'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { inlet { type fixedValue; value uniform (0 0 0); } outlet { type fixedValue; value uniform (0 0 0); }
 bottom { type fixedValue; value uniform (0 0 0); }
 top { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0 -0.05 0))); }
 frontAndBack { type empty; } }
EOF2
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
}
