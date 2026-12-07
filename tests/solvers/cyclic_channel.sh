#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# cyclicChannelCase <dst> <motion-solver-dictionary> <point-field>: the
# deforming channel made periodic in x (cyclic left/right), the top wall
# moving down over 0.25 < x < 0.5 only, points moved by the given Laplacian
# solver (point field pointDisplacement or pointMotionUy). Needs
# deformingChannel (deforming_channel.sh) and fd. Sourced by the validation
# scripts.
cyclicChannelCase() {  # dst motion-solver-dictionary point-field
    local c=$1
    deformingChannel "$c"
    rm -rf "$c/constant/polyMesh" "$c/0/pointDisplacement"
    cat > "$c/system/blockMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (0.25 0 0) (0.5 0 0) (1 0 0) (0 0.1 0) (0.25 0.1 0) (0.5 0.1 0) (1 0.1 0)
          (0 0 0.01) (0.25 0 0.01) (0.5 0 0.01) (1 0 0.01) (0 0.1 0.01) (0.25 0.1 0.01) (0.5 0.1 0.01) (1 0.1 0.01));
blocks (hex (0 1 5 4 8 9 13 12) (10 16 1) simpleGrading (1 1 1)
        hex (1 2 6 5 9 10 14 13) (10 16 1) simpleGrading (1 1 1)
        hex (2 3 7 6 10 11 15 14) (20 16 1) simpleGrading (1 1 1));
boundary
(
    left { type cyclic; neighbourPatch right; faces ((0 8 12 4)); }
    right { type cyclic; neighbourPatch left; faces ((3 7 15 11)); }
    bottom { type wall; faces ((0 1 9 8) (1 2 10 9)); }
    outlet { type patch; faces ((2 3 11 10)); }
    topLeft { type wall; faces ((5 13 14 6)); }
    topRight { type wall; faces ((4 12 13 5) (6 14 15 7)); }
    frontAndBack { type empty; faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)); }
);
EOF2
    cat > "$c/0/U" <<'EOF2'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (1 0 0);
boundaryField { left { type cyclic; } right { type cyclic; } bottom { type noSlip; } outlet { type zeroGradient; }
 topLeft { type movingWallVelocity; value uniform (0 0 0); } topRight { type noSlip; } frontAndBack { type empty; } }
EOF2
    cat > "$c/0/p" <<'EOF2'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { left { type cyclic; } right { type cyclic; } bottom { type zeroGradient; }
 outlet { type fixedValue; value uniform 0; } topLeft { type zeroGradient; } topRight { type zeroGradient; }
 frontAndBack { type empty; } }
EOF2
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs (fvMotionSolvers);\n%s\n' \
        "$2" > "$c/constant/dynamicMeshDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$c/constant/turbulenceProperties"
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
    local cell=cellDisplacement point=pointDisplacement zero="(0 0 0)" down="table ((0 (0 0 0)) (1 (0 -0.05 0)))"
    if [ "$3" = pointMotionUy ]; then cell=cellMotionUy point=pointMotionUy zero=0 down="constant -0.05"; fi
    fd -entry "solvers/\"cellDisplacement(|Final)\"" -remove "$c/system/fvSolution"
    fd -entry "solvers/\"$cell(|Final)\"" -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    local cls=pointVectorField dims="[0 1 0 0 0 0 0]"
    [ "$3" = pointMotionUy ] && cls=pointScalarField dims="[0 1 -1 0 0 0 0]"
    cat > "$c/0/$point" <<EOF2
FoamFile { version 2.0; format ascii; class $cls; object $point; }
dimensions $dims; internalField uniform $zero;
boundaryField { left { type cyclic; } right { type cyclic; }
 bottom { type fixedValue; value uniform $zero; } outlet { type fixedValue; value uniform $zero; }
 topLeft { type uniformFixedValue; uniformValue $down; } topRight { type fixedValue; value uniform $zero; }
 frontAndBack { type empty; } }
EOF2
}
