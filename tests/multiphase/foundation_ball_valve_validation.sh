#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM 13 compressibleVoF ballValve tutorial: a
# ball valve (cellZone ball) turning inside a pipe, coupled to it through
# moving non-conformal couples (nonConformalCyclic, restitched at each
# move), cavitating water (compressible::VoFCavitation, SchnerrSauer) from
# the H2O liquidProperties against perfectGas vapour, realizableKE with
# wall functions, a `bound` fvConstraint on p, limitedLinear on
# div(rhoPhi,U) with a cellLimited grad(U). OpenFOAM v1912, which CI
# installs, has none of this, so the case is compared with the results
# OpenFOAM 13's foamRun computed for it, stored gzipped in
# tests/multiphase/data/foundationBallValve with the mesh (the tutorial's
# blockMesh with nCore 4, nPipe 3, nLength 8: 2,048 cells; VelaCFD's
# blockMesh has no triSurface projection yet) and the start fields
# (potentialFoam -pName p_rgh).
#
# What it checks (OpenFOAM 13 rules):
#   - a limited vector scheme limits on magSqr(U), whose gradient takes the
#     scheme of grad(magSqr(U)) (the default here), not grad(U)'s;
#   - compressibleVoF keeps the velocity Uf, re-interpolated from U on the
#     restitched faces;
#   - the pressure bound averages the coupled faces' neighbour values of
#     the current pressure;
#   - realizableKE: the wall cells' stitched wall-area fractions in the
#     epsilon equation and boundEpsilon (0.09 k^2/(nutMaxCoeff nu)).
# The cavitating start amplifies round-off fast: OpenFOAM 13 against itself
# with the points moved by 1e-12 of their size differs by 1e-5 after one
# step and 3e-4 after three, so the case runs 2 steps (dt 1e-5, solvers to
# 1e-14) and is compared to TOL (VelaCFD is 2e-5 off in alpha.vapour, 4e-6
# in nut, 4e-7 in p_rgh). Must-fail control: the ball turning 1% faster.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored mesh, start
# fields and reference from $FOAM_TUTORIALS.
#
# Usage: tests/multiphase/foundation_ball_valve_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_ball_valve_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_ball_valve_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationBallValve"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BALL_VALVE_TOL:-1e-4}
OMEGA=-39.269908169872416
END=2e-05
COMPARED="U p_rgh alpha.vapour T k epsilon nut phi"
MESH="boundary cellZones faces neighbour owner points"
START="Phi T U alpha.vapour epsilon k nut p p_rgh phi"
[ "${MAKE_REFERENCE:-}" = 1 ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

dicts() {  # dir omega
    local c=$1
    mkdir -p "$c/system" "$c/constant"
    { header dictionary controlDict
      cat <<EOF
solver compressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-5;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes
{
    default Gauss linear;
    grad(U) cellLimited Gauss linear 1;
    grad(k) cellLimited Gauss linear 1;
    grad(epsilon) cellLimited Gauss linear 1;
}
divSchemes
{
    default none;
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss limitedLinear 1;
    div(rhoPhi,K) Gauss limitedLinear 1;
    div(phi,p) Gauss upwind;
    div(alphaRhoPhi,e) Gauss limitedLinear 1;
    div(alphaRhoPhi,T) Gauss upwind;
    div(rhoPhi,k) Gauss upwind;
    div(rhoPhi,epsilon) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.vapour.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000;
    }
    "pcorr.*" { solver GAMG; smoother GaussSeidel; tolerance 1e-14; relTol 0; }
    p_rgh { $pcorr; }
    p_rghFinal { $p_rgh; }
    Phi { $p_rgh; }
    "(U|T|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "(U|T|k|epsilon)Final" { $U; }
}
potentialFlow { nNonOrthogonalCorrectors 10; }
PIMPLE
{
    momentumPredictor no; correctPhi yes; correctMeshPhi no;
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvConstraints; echo 'boundp { type bound; field p; min 100; }'; } > "$c/system/fvConstraints"
    { header dictionary createNonConformalCouplesDict
      cat <<'EOF'
nonConformalCouples
{
    nonConformal { patches (pipeNonCouple ballNonCouple); moveUpdate detect; }
}
EOF
    } > "$c/system/createNonConformalCouplesDict"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody;
    cellZone ball; solidBodyMotionFunction rotatingMotion;
    origin (0 0 0); axis (0 0 1); omega $2;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model realizableKE; turbulence on; }'; } \
        > "$c/constant/momentumTransport"
    { header dictionary phaseProperties; echo 'phases (vapour water); sigma { type liquidProperties; phase water; }'; } \
        > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water
      echo 'thermoType { type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy; }'
      echo 'mixture { H2O; }'; } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.vapour
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport sutherland; thermo janaf;
    energy sensibleInternalEnergy; equationOfState perfectGas; specie specie;
}
mixture
{
    specie { molWeight 18.0153; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (2.67215 0.00305629 -8.73026e-07 1.201e-10 -6.39162e-15 -29899.2 6.86282);
        lowCpCoeffs (3.38684 0.00347498 -6.3547e-06 6.96858e-09 -2.50659e-12 -30208.1 2.59023);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
EOF
    } > "$c/constant/physicalProperties.vapour"
    { header dictionary fvModels
      echo 'VoFCavitation { type compressible::VoFCavitation; model SchnerrSauer; liquid water;'
      echo '    pSat 2300; n 1.6e+13; dNuc 2.0e-06; Cc 1; Cv 1; }'; } > "$c/constant/fvModels"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    T=${FOAM_TUTORIALS:?source OpenFOAM 13 first}
    c=$WORK/ref
    rm -rf "${WORK:?}/ref"; mkdir -p "$c/constant/geometry"
    cp -r "$T/compressibleVoF/ballValve/0" "$c/"
    cp "$T/resources/geometry/ballValve-torus.obj.gz" "$c/constant/geometry/"
    dicts "$c" "$OMEGA"
    sed 's/^nCore .*/nCore 4;/; s/^nPipe .*/nPipe 3;/; s/^nLength .*/nLength 8;/' \
        "$T/resources/blockMesh/ballValve" > "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples > log.ncc 2>&1 &&
        cp 0/U.orig 0/U && foamFormatConvert -constant > log.ffc 2>&1 &&
        potentialFoam -pName p_rgh > log.potentialFoam 2>&1) || { echo "OpenFOAM failed meshing"; exit 1; }
    rm -rf "${DATA:?}"; mkdir -p "$DATA/mesh" "$DATA/0" "$DATA/ref"
    for f in $MESH; do gzip -9 -n -c "$c/constant/polyMesh/$f" > "$DATA/mesh/$f.gz"; done
    for f in $START; do gzip -9 -n -c "$c/0/$f" > "$DATA/0/$f.gz"; done
    (cd "$c" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for the run"; exit 1; }
    for f in $COMPARED; do gzip -9 -n -c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

setUp() {  # dir omega
    local c=$1 f
    rm -rf "$c"; mkdir -p "$c/constant/polyMesh" "$c/0"
    dicts "$c" "$2"
    for f in $MESH; do gunzip -c "$DATA/mesh/$f.gz" > "$c/constant/polyMesh/$f"; done
    for f in $START; do gunzip -c "$DATA/0/$f.gz" > "$c/0/$f"; done
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

r=$WORK/reference
rm -rf "$r"; mkdir -p "$r"
for f in $COMPARED; do gunzip -c "$DATA/ref/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" "$OMEGA"
runVela "$WORK/case"
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $COMPARED; then
    echo "PASS ballValve (2 steps, moving non-conformal couples, cavitation)"
else
    echo "FAIL ballValve"; fail=1
fi

setUp "$WORK/control" "-39.66260725156614"
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $COMPARED > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "FAIL must-fail control (ball 1% faster) passed"; fail=1
else
    echo "PASS must-fail control (ball 1% faster)"
fi

[ "$fail" = 0 ] && echo "foundationBallValve: all cases passed"
exit "$fail"
