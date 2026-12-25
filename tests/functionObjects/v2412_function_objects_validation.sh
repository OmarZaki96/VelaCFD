#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412 function-object forms that OpenFOAM
# v1912, which CI installs, does not have, against stored output of OpenFOAM
# v2412 (tests/functionObjects/data/v2412FunctionObjects, 17 digits). The
# case: pisoFoam kEpsilon in a 0.1 x 0.1 x 0.01 lid-driven cavity (20 x 20
# cells), the div(phi,U) scheme CoBlended (limitedLinearV/linearUpwind), 3
# steps, and:
#   blendingFactor of CoBlended, add of k and its old time k_0,
#   zeroGradient with a field pattern, the histogram models equalBinWidth
#   and unequalBinWidth, yPlus with nutkWallFunction (v2412's viscous
#   sublayer branch), volFieldValue CoV and writeFields, momentum with
#   writeMomentum and its results averaged by valueAverage (v2412 file
#   name; windowType approximate and exact; results of sets), multiply of
#   two vectors and of a scalar and that tensor, grad of the flux phi, log
#   and pow (with timeEnd at the end time: OpenFOAM's half-step rule),
#   solverInfo residual fields of the PISO solves (vector components too), surfaceInterpolate of a missing field, norm (L1, max, composite),
#   proudmanAcousticPower (v2412 field names without the object prefix),
#   LambVector, and writePrecision of each object's file.
# Fields and postProcessing tables must agree within 1e-9 of their largest
# value (they agree to ~1e-12).
# Must-fail control: CoBlended Co2 0.05 -> 0.06 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/v2412_function_objects_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_function_objects_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_function_objects_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412FunctionObjects"
FIELDS="$HERE/../solvers/compare_fields.py"
POST="$HERE/compare_postprocessing.py"
TOL=${VELA_FO_TOL:-1e-9}
END=0.015
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

turbField() {  # case name class dimensions value wall
    { header "$3" "$2"
      cat <<EOF
dimensions $4;
internalField uniform $5;
boundaryField
{
    "(movingWall|fixedWalls)" { $6 }
    frontAndBack { type empty; }
}
EOF
    } > "$1/0/$2"
}

makeCase() {  # dir Co2
    local c=$1 co2=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.005;
writeControl timeStep; writeInterval 3; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    blendingFactor1 { type blendingFactor; libs (fieldFunctionObjects); field U; result blendingFactorField;
        tolerance 0.001; writePrecision 8; writeControl writeTime; }
    add1 { type add; libs (fieldFunctionObjects); fields (k k_0); result kTotal; writeControl writeTime; }
    zeroGradient1 { type zeroGradient; libs (fieldFunctionObjects); fields ("(epsilon|omega)"); writeControl writeTime; }
    histogram1 { type histogram; libs (fieldFunctionObjects); field p; model equalBinWidth; nBins 20; min -0.5; max 0.5;
        writePrecision 6; writeControl writeTime; }
    histogram2 { type histogram; libs (fieldFunctionObjects); field k; model unequalBinWidth;
        ranges ((0 0.0001) (0.0001 0.0004) (0.0004 0.001) (0.001 0.01)); writePrecision 7; writeControl writeTime; }
    yPlus1 { type yPlus; libs (fieldFunctionObjects); writePrecision 10; writeControl writeTime; }
    volFieldValue1 { type volFieldValue; libs (fieldFunctionObjects); fields (p U); operation CoV; regionType all;
        writeFields true; writePrecision 8; writeControl writeTime; }
    momentum1 { type momentum; libs (fieldFunctionObjects); regionType all; writeMomentum yes; rhoRef 1.0;
        useNamePrefix true; writePrecision 10; writeControl writeTime; }
    valueAverage1 { type valueAverage; libs (fieldFunctionObjects); functionObject momentum1;
        fields (momentum_x momentum_y momentum_z); window 0.01; windowType approximate; writePrecision 10;
        writeControl writeTime; }
    valueAverage2 { type valueAverage; libs (fieldFunctionObjects); functionObject momentum1;
        fields (momentum_x momentum_y momentum_z); window 0.012; windowType exact; writePrecision 10;
        writeControl writeTime; }
    surfaceInterpolate1 { type surfaceInterpolate; libs (fieldFunctionObjects);
        fields ((U surfaceU) (divU surfaceDivU)); writeControl writeTime; }
    normL1 { type norm; libs (fieldFunctionObjects); field U; norm L1; result norm_U_L1; executeControl writeTime;
        writeControl writeTime; }
    normMax { type norm; libs (fieldFunctionObjects); field U; norm max; result norm_U_max; executeControl writeTime;
        writeControl writeTime; }
    normComposite { type norm; libs (fieldFunctionObjects); field k; norm composite; divisor constant 2;
        result norm_k_composite; executeControl writeTime; writeControl writeTime; }
    proudman1 { type proudmanAcousticPower; libs (fieldFunctionObjects); alphaEps 0.1; aRef 340; rhoInf 1.0;
        writeControl writeTime; }
    LambVector1 { type LambVector; libs (fieldFunctionObjects); field U; writeControl writeTime; }
    multiplyUU { type multiply; libs (fieldFunctionObjects); fields (U U_0); result UU0; writeControl writeTime; }
    multiplykUU { type multiply; libs (fieldFunctionObjects); fields (k UU0); result kUU0; writeControl writeTime; }
    gradPhi1 { type grad; libs (fieldFunctionObjects); field phi; result gradPhi; writeControl writeTime; }
    log1 { type log; libs (fieldFunctionObjects); field k; clip 1e-3; checkDimensions false; scale 1.5; offset 0.5;
        result logk; timeEnd $END; writeControl writeTime; }
    pow1 { type pow; libs (fieldFunctionObjects); field k; n 0.25; checkDimensions false; scale 0.5; offset 2.5;
        result powk; timeEnd $END; writeControl writeTime; }
    solverInfo1 { type solverInfo; libs (utilityFunctionObjects); fields (p U k); writeResidualFields true;
        writeControl writeTime; }
    sampleK { type sets; libs (sampling); interpolationScheme cell; setFormat raw; fields (k U);
        sets (line { type uniform; axis x; start (0.0035 0.0525 0.005); end (0.0965 0.0525 0.005); nPoints 6; }); }
    streamLine1 { type streamLine; libs (fieldFunctionObjects); U U; fields (U p k); setFormat vtk;
        direction forward; lifeTime 2; cloud particleTracks; nSubCycle 1; interpolationScheme cellPoint;
        seedSampleSet { type uniform; axis x; start (0.0035 0.0525 0.005); end (0.0965 0.0525 0.005); nPoints 6; }
        writeControl writeTime; }
    valueAverage3 { type valueAverage; libs (fieldFunctionObjects); functionObject sampleK;
        fields ("average(k)" "max(line,k)" "size(line,k)"); writePrecision 10; writeControl writeTime; }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss CoBlended 0.01 limitedLinearV 1 $co2 linearUpwind grad(U);
    div(phi,k) Gauss limitedLinear 1;
    div(phi,epsilon) Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-05;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo "simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    "(movingWall|fixedWalls)" { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
    turbField "$c" k volScalarField "[0 2 -2 0 0 0 0]" 0.00325 "type kqRWallFunction; value uniform 0.00325;"
    turbField "$c" epsilon volScalarField "[0 2 -3 0 0 0 0]" 0.000765 \
        "type epsilonWallFunction; value uniform 0.000765;"
    turbField "$c" nut volScalarField "[0 2 -1 0 0 0 0]" 0 "type nutkWallFunction; value uniform 0;"
}

FIELD_LIST="U p k epsilon nut blendingFactorField kTotal zeroGradient(epsilon) yPlus momentum1:momentum surfaceU
norm_U_L1 norm_U_max norm_k_composite P_A L_P LambVector UU0 kUU0 gradPhi logk powk
initialResidual:p initialResidual:Ux initialResidual:Uy initialResidual:k"
IOFIELD_LIST="p_all U_all"
POST_LIST="blendingFactor1 histogram1 histogram2 yPlus1 volFieldValue1 momentum1 valueAverage1 valueAverage2 valueAverage3 sampleK sets/streamLine1"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0.05
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/fields" "$REF/postProcessing"
    for f in $FIELD_LIST $IOFIELD_LIST; do cp "$of/$END/$f" "$REF/fields/"; done
    for d in $POST_LIST; do mkdir -p "$REF/postProcessing/$(dirname "$d")" && cp -r "$of/postProcessing/$d" "$REF/postProcessing/$d"; done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
# The stored tables in the layout compare_postprocessing.py reads.
refCase=$WORK/ref
rm -rf "$refCase" && mkdir -p "$refCase" && cp -r "$REF/postProcessing" "$refCase/"
fail=0
c=$WORK/cavity
makeCase "$c" 0.05
runCase "$c" || fail=1
if [ $fail = 0 ]; then
    grep -q "OpenFOAM v2412 forms" "$c/log.run" || { echo "the v2412 forms were not selected"; fail=1; }
    echo "-- fields"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/fields" "$TOL" $FIELD_LIST || fail=1
    for f in $IOFIELD_LIST; do
        python3 - "$c/$END/$f" "$REF/fields/$f" "$TOL" <<'EOF' || fail=1
import re, sys
def values(p):
    t = open(p).read()
    body = t[t.index('}', t.index('FoamFile')) + 1:]
    body = re.sub(r'//.*', '', body)
    return [float(x) for x in re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', body)][1:]
a, b = values(sys.argv[1]), values(sys.argv[2])
tol = float(sys.argv[3])
scale = max(max(abs(x) for x in b), 1e-300)
d = max(abs(x - y) for x, y in zip(a, b)) / scale if len(a) == len(b) else float('inf')
print(f"  {sys.argv[1].split('/')[-1]}: rel {d:.3e}")
sys.exit(0 if d <= tol else 1)
EOF
    done
    echo "-- postProcessing"
    python3 "$POST" "$c" "$refCase" "$TOL" || fail=1
fi
ctl=$WORK/cavity_control
makeCase "$ctl" 0.06
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/fields" "$TOL" $FIELD_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (CoBlended Co2 0.05 -> 0.06) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (CoBlended Co2 0.05 -> 0.06): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 function objects validation: PASS" ||
    { echo "v2412 function objects validation: FAIL"; exit 1; }
