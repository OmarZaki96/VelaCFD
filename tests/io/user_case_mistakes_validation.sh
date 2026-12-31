#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Mistakes a new user makes in their own case must stop (or warn) with a
# message that says what to change and where, as OpenFOAM v2412 does.
# A small v2412-style RAS cavity (simpleFoam, kEpsilon) runs; then each of
# these must stop with its message:
#   - U with dimensions [0 1 0 0 0 0 0] (OpenFOAM: "Incompatible dimensions"),
#   - nu given with the dimensions of [0 2 -2 0 0 0 0], and a negative nu,
#   - a misspelt scheme, turbulence model and linear solver (the closest
#     names are suggested),
#   - a patch without its `value` (the field file and patch are named),
#   - writeInterval 0 with writeControl timeStep, a misspelt writeControl
#     and ddt scheme, U written as a volScalarField,
#   - a case decomposed into 4 processors run on 2 (when mpirun is there),
#   - a linear solver, preconditioner or smoother that does not suit the
#     matrix (DILU for the symmetric p, PCG for the asymmetric U),
#   - a solution that blows up (NaN residuals: OpenFOAM's floating point
#     exception),
# and a leftover constant/momentumTransport (laminar) next to
# turbulenceProperties must not be read: the run stays kEpsilon, with a
# notice naming the file left over. Before this, the dimensions, the nu
# and the leftover file were taken silently.
#
# Usage: tests/io/user_case_mistakes_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "user_case_mistakes_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: user_case_mistakes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA="$BUILD/vela"

header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
field() {  # file class dims internal lid walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    movingWall { %s }\n    fixedWalls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 8 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      printf 'application simpleFoam;\nstartFrom startTime; startTime 0; stopAt endTime; endTime 3;\n'
      printf 'deltaT 1; writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 12;\n'
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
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
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.1; }
    "(U|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.1; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; k 0.7; epsilon 0.7; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties
      printf 'transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 1e-05;\n'
    } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      printf 'simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; }\n'
    } > "$c/constant/turbulenceProperties"
    field "$c/0/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "type fixedValue; value uniform (1 0 0);" "type noSlip;"
    field "$c/0/p" volScalarField "[0 2 -2 0 0 0 0]" "uniform 0" "type zeroGradient;" "type zeroGradient;"
    field "$c/0/k" volScalarField "[0 2 -2 0 0 0 0]" "uniform 0.00375" \
        "type kqRWallFunction; value uniform 0.00375;" "type kqRWallFunction; value uniform 0.00375;"
    field "$c/0/epsilon" volScalarField "[0 2 -3 0 0 0 0]" "uniform 0.012" \
        "type epsilonWallFunction; value uniform 0.012;" "type epsilonWallFunction; value uniform 0.012;"
    field "$c/0/nut" volScalarField "[0 2 -1 0 0 0 0]" "uniform 0" \
        "type nutkWallFunction; value uniform 0;" "type nutkWallFunction; value uniform 0;"
    (cd "$c" && "$VELA" blockMesh > log.blockMesh 2>&1)
}

fails=0
mustStop() {  # name text-expected (the case is $WORK/<name>)
    local c="$WORK/$1"
    local rc=0
    (cd "$c" && "$VELA" > log 2>&1) || rc=$?
    if [ $rc -eq 0 ]; then
        echo "FAIL $1: the run did not stop"; fails=$((fails + 1))
    elif ! grep -qF -- "$2" "$c/log"; then
        echo "FAIL $1: the message lacks: $2"; grep -A2 "FATAL" "$c/log" | head -4; fails=$((fails + 1))
    else
        echo "ok   $1 stops: $(grep -A1 FATAL "$c/log" | tail -1 | cut -c1-160)"
    fi
}

# Control: the case runs, with kEpsilon.
setUp "$WORK/base"
(cd "$WORK/base" && "$VELA" > log 2>&1)
grep -q "Selecting RAS model kEpsilon" "$WORK/base/log" || { echo "FAIL base: no kEpsilon"; exit 1; }
echo "ok   base case runs"

setUp "$WORK/dimsU"; sed -i 's/^dimensions .*/dimensions [0 1 0 0 0 0 0];/' "$WORK/dimsU/0/U"
mustStop dimsU "0/U: dimensions [0 1 0 0 0 0 0] are not those of U, a velocity: write [0 1 -1 0 0 0 0]"
setUp "$WORK/dimsNu"; sed -i 's/^nu .*/nu [0 2 -2 0 0 0 0] 1e-05;/' "$WORK/dimsNu/constant/transportProperties"
mustStop dimsNu "nu has dimensions [0 2 -2 0 0 0 0], but a kinematic viscosity is [0 2 -1 0 0 0 0]"
setUp "$WORK/negNu"; sed -i 's/^nu .*/nu [0 2 -1 0 0 0 0] -1e-05;/' "$WORK/negNu/constant/transportProperties"
mustStop negNu "nu is negative (-1e-05)"
setUp "$WORK/scheme"; sed -i 's/linearUpwind grad(U)/linearUpwnd grad(U)/' "$WORK/scheme/system/fvSchemes"
mustStop scheme "fvSchemes: divSchemes/div(phi,U): unknown interpolation scheme 'linearUpwnd'"
grep -qF "did you mean linearUpwind" "$WORK/scheme/log" || { echo "FAIL scheme: no suggestion"; fails=$((fails + 1)); }
setUp "$WORK/model"; sed -i 's/RASModel kEpsilon;/RASModel kEpsilonn;/' "$WORK/model/constant/turbulenceProperties"
mustStop model "RAS model 'kEpsilonn' is not implemented; did you mean kEpsilon"
setUp "$WORK/solver"; sed -i 's/solver GAMG;/solver GAMMG;/' "$WORK/solver/system/fvSolution"
mustStop solver "fvSolution: solvers/p: unknown linear solver 'GAMMG' (did you mean GAMG?)"
setUp "$WORK/value"; sed -i 's/type fixedValue; value uniform (1 0 0);/type fixedValue;/' "$WORK/value/0/U"
mustStop value "0/U: boundaryField/movingWall: missing entry 'value'"

setUp "$WORK/write0"; sed -i 's/writeInterval 3;/writeInterval 0;/' "$WORK/write0/system/controlDict"
mustStop write0 "writeInterval 0 with writeControl timeStep: the interval is a number of time steps, so it must be 1 or more"
setUp "$WORK/writeControl"; sed -i 's/writeControl timeStep;/writeControl timeStp;/' "$WORK/writeControl/system/controlDict"
mustStop writeControl "system/controlDict: unknown writeControl 'timeStp' (did you mean timeStep?)"
setUp "$WORK/ddt"; sed -i 's/default steadyState;/default steadyStat;/' "$WORK/ddt/system/fvSchemes"
mustStop ddt "unknown ddt scheme 'steadyStat' (did you mean steadyState?)"
setUp "$WORK/class"; sed -i 's/class volVectorField;/class volScalarField;/' "$WORK/class/0/U"
mustStop class "0/U: class volScalarField, but U is a vector field: write class volVectorField"
# Linear solver settings that do not suit the matrix: OpenFOAM selects by
# the matrix kind (p is symmetric, U asymmetric) and stops.
setUp "$WORK/symDILU"; sed -i 's/p { solver GAMG; smoother GaussSeidel;/p { solver PCG; preconditioner DILU;/' "$WORK/symDILU/system/fvSolution"
mustStop symDILU "solvers/p: Unknown symmetric matrix preconditioner type DILU"
setUp "$WORK/asymPCG"; sed -i 's/"(U|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel;/"(U|k|epsilon)" { solver PCG; preconditioner DIC;/' "$WORK/asymPCG/system/fvSolution"
mustStop asymPCG "Unknown asymmetric matrix solver type PCG"
setUp "$WORK/symSmoother"; sed -i 's/p { solver GAMG; smoother GaussSeidel;/p { solver GAMG; smoother DILUGaussSeidel;/' "$WORK/symSmoother/system/fvSolution"
mustStop symSmoother "solvers/p: Unknown symmetric matrix smoother type DILUGaussSeidel"
# A blown-up solution stops (OpenFOAM: floating point exception) instead
# of running on and writing NaN fields.
setUp "$WORK/nan"; sed -i 's/^internalField uniform (0 0 0);/internalField uniform (1e200 0 0);/' "$WORK/nan/0/U"
mustStop nan "has a residual that is not a finite number"

# A leftover momentumTransport: not read in a v2412-style case.
setUp "$WORK/leftover"
{ header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$WORK/leftover/constant/momentumTransport"
(cd "$WORK/leftover" && "$VELA" > log 2>&1)
if grep -q "Selecting RAS model kEpsilon" "$WORK/leftover/log" &&
   grep -qF "constant/momentumTransport: this case is read as an ESI OpenFOAM case, which reads turbulenceProperties" \
       "$WORK/leftover/log"; then
    echo "ok   leftover momentumTransport is not read, and a notice says so"
else
    echo "FAIL leftover: $(grep -E "Selecting .*model|momentumTransport" "$WORK/leftover/log" | head -3)"; fails=$((fails + 1))
fi
for f in U p k epsilon nut; do
    if ! cmp -s "$WORK/base/3/$f" "$WORK/leftover/3/$f"; then echo "FAIL leftover: 3/$f differs from the base case"; fails=$((fails + 1)); fi
done

# A case decomposed into 4 processors, run on 2.
if command -v mpirun > /dev/null && [ "$("$VELA" -help 2>&1 | grep -c -- "-parallel")" -gt 0 ]; then
    [ "$(id -u)" = 0 ] && export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    setUp "$WORK/procs"
    { header dictionary decomposeParDict; printf 'numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n'; } \
        > "$WORK/procs/system/decomposeParDict"
    (cd "$WORK/procs" && "$VELA" decomposePar > log.decomposePar 2>&1)
    rc=0
    (cd "$WORK/procs" && timeout 300 mpirun --oversubscribe -np 2 "$VELA" -parallel > log 2>&1) || rc=$?
    if [ $rc -ne 0 ] && grep -qF "decomposed into 4 processor directories but 2 processes were started; run with mpirun -np 4" "$WORK/procs/log"; then
        echo "ok   4 processor directories on 2 processes stops"
    elif grep -qi "MPI.*not\|no MPI" "$WORK/procs/log"; then
        echo "skip procs: this build has no MPI"
    else
        echo "FAIL procs (rc $rc)"; tail -5 "$WORK/procs/log"; fails=$((fails + 1))
    fi
fi

if [ $fails -ne 0 ]; then echo "FAIL: $fails check(s)"; exit 1; fi
echo "PASS: user case mistakes stop or warn with their message"
