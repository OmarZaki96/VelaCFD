#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a uniformDimensionedScalarField that a coded function
# object makes and keeps in the run's registry (OpenFOAM v2412's
# mesh/blockMesh/pipe pattern): codeRead builds the value with an IOobject
# on mesh().thisDb() and the constant instance (Time::constant()), stores
# it, and codeExecute finds it again with io.db().lookupObjectRef (or
# mesh().getObjectPtr), changes it and prints it with Info (name, dimensions
# and value).
#
# Case: a 2-D lid-driven box (6x6 cells), icoFoam, 4 steps.
# Checked: the code's log lines against the stored v2412 log (same lines,
# same order). Must-fail control: the same case with a different step in
# the code, whose lines must differ from the stored ones.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/coded/v2412_uniform_scalar_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_uniform_scalar_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_uniform_scalar_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412UniformScalar"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

setup() {  # <dir> <step>
    local d=$1 step=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<X
application     icoFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.04;
deltaT          0.01;
writeControl    timeStep;
writeInterval   10;
purgeWrite      0;
writeFormat     ascii;
writePrecision  12;
timePrecision   6;
runTimeModifiable false;
functions
{
    gain
    {
        type            coded;
        libs            (utilityFunctionObjects);
        name            gainControl;
        codeRead
        #{
            const IOobject io("gainValue", mesh().time().constant(), mesh().thisDb());
            if (!io.db().foundObject<uniformDimensionedScalarField>(io.name()))
            {
                Info<< "Storing " << io.name() << endl;
                auto* g = new uniformDimensionedScalarField(io, dimless, 0.5);
                g->store();
            }
        #};
        codeExecute
        #{
            const IOobject io("gainValue", mesh().time().constant(), mesh().thisDb());
            uniformDimensionedScalarField& g =
                io.db().lookupObjectRef<uniformDimensionedScalarField>(io.name());
            g.value() = min(0.62, g.value() + $step);
            const auto* same = mesh().getObjectPtr<uniformDimensionedScalarField>("gainValue");
            Info<< "gain now " << g << " (same object: " << (same == &g) << ")" << endl;
        #};
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 6 1) simpleGrading (1 1 1) );
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$d/system/fvSolution"
    { header dictionary transportProperties; echo 'nu 0.01;'; } > "$d/constant/transportProperties"
    { header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { lid { type zeroGradient; } walls { type zeroGradient; } frontAndBack { type empty; } }
X
    } > "$d/0/p"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type fixedValue; value uniform (1 0 0); }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/U"
}

lines() { grep -E "^(Storing|gain now)" "$1" || true; }

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoFoam >/dev/null || { echo "MAKE_REFERENCE needs OpenFOAM v2412 sourced"; exit 1; }
    setup "$WORK/of" 0.05
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.icoFoam 2>&1)
    mkdir -p "$REF"
    lines "$WORK/of/log.icoFoam" > "$REF/log.lines"
    echo "reference written: $REF/log.lines"; cat "$REF/log.lines"
    exit 0
fi

run() {  # <dir> <step>
    setup "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -solver icoFoam > log.icoFoam 2>&1) ||
        { echo "  vela failed in $1:"; tail -5 "$1/log.icoFoam"; return 1; }
    lines "$1/log.icoFoam" > "$1/log.lines"
}

fail=0
echo "== uniformDimensionedScalarField in a coded function object (must PASS)"
run "$WORK/vela" 0.05
if cmp -s "$REF/log.lines" "$WORK/vela/log.lines"; then
    echo "  $(wc -l < "$REF/log.lines") log lines identical to v2412"
else
    echo "  log lines differ from v2412  FAILED"; diff "$REF/log.lines" "$WORK/vela/log.lines" | head -10; fail=1
fi

echo "== a different step in the code (must FAIL)"
run "$WORK/control" 0.04
if cmp -s "$REF/log.lines" "$WORK/control/log.lines"; then
    echo "  control matched the reference: the check is blind  FAILED"; fail=1
else
    echo "  detected (as required)"
fi

[ $fail = 0 ] && echo "v2412UniformScalar gate: PASS" || { echo "v2412UniformScalar gate: FAIL"; exit 1; }
