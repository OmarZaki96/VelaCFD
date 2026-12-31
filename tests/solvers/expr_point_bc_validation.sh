#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The exprValue point condition (pointDisplacement) against OpenFOAM v1912:
# the floatingObject tutorial's tank (one fluid, laminar, pimpleFoam) with
# its box moved by sixDoFRigidBodyMotion or rigidBodyMotion, 10 steps of
# 5e-3 s, the top patch open (fixed p) so that its points can move.
#
#   exprTop     sixDoF; the top moved by an expression of time(), pts()
#               components, variables, sin() and weightAverage()
#   exprBody    sixDoF; the box's own patch: pointDisplacement (on the
#               patch's own points: its previous values, as v1912 updates
#               the condition after putting them back) plus a drift and a
#               ternary on pts()
#   exprRigid   rigidBodyMotion; both
#
# v1912's Laplacian motion solvers cannot run exprValue (the cell motion
# field gets the finite-volume type exprValue, which does not exist): the
# script checks that both codes stop on such a case.
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. Must-fail control: a
# changed coefficient in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/expr_point_bc_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: expr_point_bc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE=${COMPARE:-$HERE/compare_fields.py}
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/floatingObject" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), work dir: $WORK"

# makeCase dir "atmosphere condition" "floatingObject condition" "dynamicMeshDict entries"
makeCase() {
    local c=$1
    rm -rf "$c" && mkdir -p "$c/constant" "$c/system" "$c/0"
    cp "$TUT/multiphase/interFoam/RAS/floatingObject/system/"{blockMeshDict,topoSetDict} "$c/system/"
    cat > "$c/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.005;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 16; timeFormat general; timePrecision 6;
EOF
    cat > "$c/system/fvSchemes" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
    "cellDisplacement.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }\ntransportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 1e-4;\n' \
        > "$c/constant/transportProperties"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$c/constant/turbulenceProperties"
    printf 'FoamFile { version 2.0; format ascii; class volVectorField; object U; }\ndimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { stationaryWalls { type noSlip; } atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); } floatingObject { type movingWallVelocity; value uniform (0 0 0); } }\n' \
        > "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object p; }\ndimensions [0 2 -2 0 0 0 0]; internalField uniform 0;\nboundaryField { stationaryWalls { type zeroGradient; } floatingObject { type zeroGradient; } atmosphere { type fixedValue; value uniform 0; } }\n' \
        > "$c/0/p"
    cat > "$c/0/pointDisplacement" <<EOF
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    stationaryWalls { type fixedValue; value uniform (0 0 0); }
    atmosphere { $2 }
    floatingObject { $3 }
}
EOF
    cat > "$c/constant/dynamicMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
$4
EOF
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1) ||
        { echo "$c: mesh generation failed"; exit 1; }
}

sixDoF='motionSolverLibs (sixDoFRigidBodyMotion);
motionSolver sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{
    patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
    centreOfMass (0.5 0.45 0.35); mass 15; momentOfInertia (0.36 0.425 0.1625);
    velocity (0.1 0 0); angularMomentum (0.01 0.02 0.03); g (0 0 -9.81);
    rho rhoInf; rhoInf 1000; report on;
    solver { type Newmark; }
}'
rigid='motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rhoInf 1000;
rigidBodyMotionCoeffs
{
    report on; rho rhoInf; g (1 -3 -9.81);
    solver { type Newmark; } accelerationRelaxation 0.8;
    bodies
    {
        floatingObject
        {
            type cuboid; mass 15; L (0.3 0.2 0.5); centreOfMass (0 0 0.25); parent root;
            transform (1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1);
            joint { type composite; joints ( { type Px; } { type Pz; } { type Ry; } ); }
            patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
        }
    }
}'
fixedTop='type fixedValue; value uniform (0 0 0);'
calcBody='type calculated; value uniform (0 0 0);'
exprTop='type exprValue;
        variables ("amp = point(0.003)" "w = point(150)*point(time())");
        valueExpr "vector(point(0), point(0), amp*sin(w)*(pts().x() - weightAverage(pts().x())))";
        value uniform (0 0 0);'
exprBody='type exprValue;
        valueExpr "pointDisplacement + (pts().z() > weightAverage(pts().z()) ? vector(point(0.0004), point(0), point(0.0002)*sin(point(300)*point(time()))) : vector(point(0.0003), point(0), point(0)))";
        value uniform (0 0 0);'

cases=(exprTop exprBody exprRigid)
makeCase "$WORK/exprTop" "$exprTop" "$calcBody" "$sixDoF"
makeCase "$WORK/exprBody" "$fixedTop" "$exprBody" "$sixDoF"
makeCase "$WORK/exprRigid" "$exprTop" "$exprBody" "$rigid"

fail=0
t=0.05
fields="U p phi pointDisplacement"
for name in "${cases[@]}"; do
    c=$WORK/$name
    echo "== $name (t = $t)"
    v="${c}_vela"
    rm -rf "$v" "${v}_control"
    mkdir -p "$v"
    cp -r "$c/0" "$c/constant" "$c/system" "$v/"
    cp -r "$v" "${v}_control"
    (cd "$c" && pimpleFoam > log.pimpleFoam 2>&1) || { echo "$name: OpenFOAM failed"; tail "$c/log.pimpleFoam"; fail=1; continue; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields || fail=1
    # Control: the drift or the amplitude changed by 2 %.
    sed -i 's/point(0.003)/point(0.00306)/; s/point(0.0004)/point(0.000408)/' "${v}_control/0/pointDisplacement"
    "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: NOT detected"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# Laplacian motion: both codes stop.
echo "== exprLaplacian (both codes refuse)"
c=$WORK/exprLaplacian
makeCase "$c" "$exprTop" 'type fixedValue; value uniform (0 0 0);' 'motionSolverLibs (fvMotionSolvers);
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity uniform; }'
if (cd "$c" && pimpleFoam > log.pimpleFoam 2>&1); then
    echo "  OpenFOAM ran exprValue with displacementLaplacian (expected it to stop)"; fail=1
elif ! grep -q "Unknown patchField type exprValue" "$c/log.pimpleFoam"; then
    echo "  OpenFOAM stopped for another reason:"; grep -A3 "FATAL" "$c/log.pimpleFoam" | head; fail=1
fi
if "$BUILD/vela" -case "$c" > "$c/log.vela" 2>&1; then
    echo "  vela ran exprValue with displacementLaplacian (expected it to stop)"; fail=1
elif ! grep -q "exprValue cannot drive a Laplacian mesh motion" "$c/log.vela"; then
    echo "  vela stopped for another reason:"; tail -3 "$c/log.vela"; fail=1
else
    echo "  both stop (as required)"
fi

[ $fail = 0 ] && echo "== all exprValue point condition cases passed"
exit $fail
