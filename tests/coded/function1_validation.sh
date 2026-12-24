#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of coded Function1 and coded PatchFunction1 entries
# (OpenFOAM 13's and v2412's `coded` type: the case's code, compiled like
# the coded conditions of tests/coded/openfoam_validation.sh):
#   of13   OpenFOAM 13 incompressibleFluid, a laminar 2-D channel: inlet
#          uniformFixedValue `uniformValue coded;` (the pitzDailyPulse
#          tutorial's cosine pulse, a vector Function1 of time, its code next
#          to the entry, with codeInclude) and an outlet pressure
#          uniformFixedValue with `uniformValue { type coded; }` (a scalar
#          Function1)
#   v2412  OpenFOAM v2412 pimpleFoam, the same channel: inlet
#          flowRateInletVelocity with a coded volumetricFlowRate (a scalar
#          Function1, with a static first-call report, as the squareBendLiq
#          tutorial) and a moving top wall uniformFixedValue whose coded
#          PatchFunction1 builds the face values from the face centres and
#          a table Function1 of its own dictionary (Function1<scalar>::New,
#          this->dictionaryContent::dict(), as the twoPhasePachuka tutorial)
#   wallh  OpenFOAM v2412 rhoSimpleFoam, the heated box of the
#          v2412WallHeatFlux gate: the roof's externalWallHeatFluxTemperature
#          `h` is a coded PatchFunction1 that looks up T on its own patch
#          (the poolEvaporation tutorial's form), 20 iterations
# 3 time steps, every linear solver converged. The Ubuntu OpenFOAM v1912
# that CI installs has neither, so the fields are compared with what
# OpenFOAM 13 and v2412 computed for the same cases (both compile the
# code), stored gzipped in tests/coded/data/function1/<case> (17 digits),
# within 1e-10 of the largest reference value.
# Must-fail controls: the pulse amplitude 0.1% higher (of13), the flow-rate
# slope 0.1% higher (v2412), the table Function1 0.1% higher (v2412) and
# the coded h slope 0.1% higher (wallh) must FAIL against the references;
# with VELA_ALLOW_SYSTEM_OPERATIONS=0 every case must be refused (`unsupported [coded]`), and code that does not
# compile must stop with the compiler's message.
#
# MAKE_REFERENCE=1 rewrites the stored references; OF13RUN="<runner>" and
# OF2412RUN="<runner>" run each OpenFOAM command as `<runner> <case dir>
# <cmd>` (OpenFOAM 13 and v2412 environments).
#
# Usage: tests/coded/function1_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "function1_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: function1_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/function1"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CODED_F1_TOL:-1e-10}
END=0.03
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

makeCase() {  # <dir> <of13|v2412> [pulse amplitude] [flow slope] [table end value] [extra code]
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    python3 - "$c" "$2" "${3:-0.5}" "${4:-50}" "${5:-0.3}" "${6:-}" <<'PY'
import sys
c, kind, amp, slope, tend, extra = sys.argv[1:7]
of13 = kind == "of13"
def header(cls, obj, extra=""):
    v = "" if of13 else "    version 2.0;\n"
    return "FoamFile\n{\n%s    format ascii;\n    class %s;\n    object %s;\n}\n" % (v, cls, obj)
def w(path, cls, obj, body):
    open(c + "/" + path, "w").write(header(cls, obj) + body)
w("system/blockMeshDict", "dictionary", "blockMeshDict", """
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.01) (1 0 0.01) (1 0.1 0.01) (0 0.1 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (30 6 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type wall; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
""")
solverLine = "solver incompressibleFluid;" if of13 else "application pimpleFoam;"
w("system/controlDict", "dictionary", "controlDict", """
%s
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.03;
deltaT 0.01;
writeControl timeStep;
writeInterval 3;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable false;
""" % solverLine)
w("system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
w("system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
""")
if of13:
    w("constant/physicalProperties", "dictionary", "physicalProperties", "\nviscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-3;\n")
    w("constant/momentumTransport", "dictionary", "momentumTransport", "\nsimulationType laminar;\n")
else:
    w("constant/transportProperties", "dictionary", "transportProperties", "\ntransportModel Newtonian;\nnu 1e-3;\n")
    w("constant/turbulenceProperties", "dictionary", "turbulenceProperties", "\nsimulationType laminar;\n")
if of13:
    inlet = """
    inlet
    {
        type            uniformFixedValue;
        uniformValue    coded;
        name            pulse;
        codeInclude
        #{
            #include "mathematicalConstants.H"
        #};
        code
        #{
            return vector
            (
                %s*(1 - cos(constant::mathematical::twoPi*min(x/0.3, 1))),
                0,
                0
            );
        #};
    }""" % amp
    top = "\n    top { type noSlip; }"
    pout = """
    outlet
    {
        type            uniformFixedValue;
        uniformValue
        {
            type        coded;
            name        pOut;
            code
            #{
                return 0.01*x;
            #};
        }
    }"""
else:
    inlet = """
    inlet
    {
        type            flowRateInletVelocity;
        volumetricFlowRate
        {
            type        coded;
            name        flow;
            code
            #{
                static bool reported(false);
                if (!reported)
                {
                    Info<< "Using coded value for volumetricFlowRate" << nl;
                    reported = true;
                }
                return 1e-4*(1 + %s*x);
            #};
        }
        value           uniform (0 0 0);
    }""" % slope
    top = """
    top
    {
        type            uniformFixedValue;
        uniformValue
        {
            type        coded;
            name        lid;
            timeFunction table ((0 0.1) (1 %s));
            code
            #{
                static autoPtr<Function1<scalar>> speed;
                const dictionary& dict = this->dictionaryContent::dict();
                if (!speed)
                {
                    speed = Function1<scalar>::New("timeFunction", dict, this->whichDb());
                }
                const polyPatch& pp = this->patch();
                const scalarField xs(pp.faceCentres().component(vector::X));
                auto tv = tmp<vectorField>::New(pp.size(), Zero);
                auto& v = tv.ref();
                forAll(xs, i)
                {
                    v[i] = vector(speed->value(x)*xs[i]*xs[i], 0, 0);
                }
                %s
                return tv;
            #};
        }
        value           uniform (0 0 0);
    }""" % (tend, extra)
    pout = "\n    outlet { type fixedValue; value uniform 0; }"
w("0/U", "volVectorField", "U", """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{%s
    outlet { type zeroGradient; }
    bottom { type noSlip; }%s
    frontAndBack { type empty; }
}
""" % (inlet, top))
w("0/p", "volScalarField", "p", """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }%s
    bottom { type zeroGradient; }
    top { type zeroGradient; }
    frontAndBack { type empty; }
}
""" % pout)
PY
    if [ -n "$MAKE_REFERENCE" ]; then
        chmod -R a+rwX "$c"
        ofrun "$2" "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
}

ofrun() {  # <of13|v2412> <case dir> <command...>
    local kind=$1 c=$2 runner
    shift 2
    if [ "$kind" = of13 ]; then runner=$OF13RUN; else runner=$OF2412RUN; fi
    if [ -n "$runner" ]; then $runner "$c" "$@"; else (cd "$c" && "$@"); fi
}

# wallh: v2412 rhoSimpleFoam, the heated box of tests/heatTransfer's
# v2412WallHeatFlux gate with the roof's externalWallHeatFluxTemperature `h`
# a coded PatchFunction1 that looks up T on its own patch (the form of the
# poolEvaporation tutorial), 20 iterations.
WALLCASE="$HERE/../heatTransfer/data/v2412WallHeatFlux/case"
WALLEND=20
makeWallCase() {  # <dir> [slope]
    local c=$1
    rm -rf "${c:?}"
    cp -r "$WALLCASE" "$c"
    python3 - "$c/0.orig/T" "${2:-2.0}" <<'PY'
import sys
path, slope = sys.argv[1:3]
s = open(path).read()
old = "        h               uniform 8;\n"
assert old in s
s = s.replace(old, """        h
        {
            type        coded;
            code
            #{
                const auto& T =
                    patch_.boundaryMesh().mesh()
                        .lookupObject<volScalarField>("T");
                auto thtc = tmp<scalarField>::New(patch_.size(), 8.0);
                auto& htc = thtc.ref();
                const scalarField Tp(T.boundaryField()[patch_.index()]);
                forAll(htc, facei)
                {
                    if (Tp[facei] >= 285.0)
                    {
                        htc[facei] = %s*Tp[facei] - 560;
                    }
                }
                return thtc;
            #};
        }
""" % slope)
open(path, "w").write(s)
PY
    if [ -n "$MAKE_REFERENCE" ]; then
        chmod -R a+rwX "$c"
        ofrun v2412 "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
    cp -r "$c/0.orig" "$c/0"
}
CASES="of13 v2412"
FIELDLIST="U p phi"

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for name in $CASES; do
        c="$WORK/$name.of"
        makeCase "$c" "$name"
        if [ "$name" = of13 ]; then app=foamRun; else app=pimpleFoam; fi
        ofrun "$name" "$c" "$app" > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; tail -20 "$c/log.run"; exit 1; }
        mkdir -p "$REF/$name"
        for f in $FIELDLIST; do gzip -9 -n -c "$c/$END/$f" > "$REF/$name/$f.gz"; done
    done
    c="$WORK/wallh.of"
    makeWallCase "$c"
    ofrun v2412 "$c" rhoSimpleFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; tail -20 "$c/log.run"; exit 1; }
    mkdir -p "$REF/wallh"
    for f in T U p; do gzip -9 -n -c "$c/20/$f" > "$REF/wallh/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

fail=0
for name in $CASES; do
    ref="$WORK/ref.$name"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in $FIELDLIST; do gunzip -c "$REF/$name/$f.gz" > "$ref/$f"; done
    c="$WORK/$name"
    makeCase "$c" "$name"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
    echo "== $name: fields at $END against OpenFOAM ($name)"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$ref" "$TOL" $FIELDLIST || fail=1
done
grep -q "Using coded value for volumetricFlowRate" "$WORK/v2412/log.vela" ||
    { echo "  v2412: the code's first-call report is missing  FAILED"; fail=1; }
[ "$(grep -c "Using coded value for volumetricFlowRate" "$WORK/v2412/log.vela")" = 1 ] ||
    { echo "  v2412: the code's static state did not persist between calls  FAILED"; fail=1; }

control() {  # <label> <case> <makeCase arguments after the kind...>
    local label=$1 name=$2 c="$WORK/control"
    shift 2
    makeCase "$c" "$name" "$@"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$c/$END" "$WORK/ref.$name" "$TOL" $FIELDLIST > /dev/null; then
        echo "  $label: the fields match the reference  FAILED"
        fail=1
    else
        echo "  $label: the fields differ from the reference, as they should"
    fi
}
control "of13 with the pulse amplitude 0.1% higher" of13 0.5005
control "v2412 with the flow-rate slope 0.1% higher" v2412 0.5 50.05
control "v2412 with the table Function1 0.1% higher" v2412 0.5 50 0.3003

for name in $CASES; do
    c="$WORK/forbidden.$name"
    makeCase "$c" "$name"
    if (cd "$c" && VELA_ALLOW_SYSTEM_OPERATIONS=0 "$BUILD/vela" -strict > log.vela 2>&1); then
        echo "  $name with VELA_ALLOW_SYSTEM_OPERATIONS=0: ran  FAILED"
        fail=1
    elif grep -q "unsupported \[coded\]" "$c/log.vela" && [ ! -d "$c/dynamicCode" ]; then
        echo "  $name with VELA_ALLOW_SYSTEM_OPERATIONS=0: refused before compiling, as it should"
    else
        echo "  $name with VELA_ALLOW_SYSTEM_OPERATIONS=0: wrong failure  FAILED"
        tail -5 "$c/log.vela"
        fail=1
    fi
done

c="$WORK/broken"
makeCase "$c" v2412 0.5 50 0.3 "const volScalarField& T = mesh().lookupObject<volScalarField>(\"T\");"
if (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "  code that does not compile: ran  FAILED"
    fail=1
elif grep -q "coded lid failed to compile" "$c/log.vela" && grep -q "dynamicCode/_vela/lid/code.C" "$c/log.vela"; then
    echo "  code that does not compile: stopped with the compiler's message, as it should"
else
    echo "  code that does not compile: wrong failure  FAILED"
    tail -5 "$c/log.vela"
    fail=1
fi

compareWall() {  # <case dir>
    local ok=0
    python3 "$FIELDS" "$1/$WALLEND" "$WORK/ref.wallh" 1e-9 T@293 U || ok=1
    python3 "$FIELDS" "$1/$WALLEND" "$WORK/ref.wallh" 1e-7 p@101325 || ok=1
    return $ok
}
rm -rf "${WORK:?}/ref.wallh"
mkdir -p "$WORK/ref.wallh"
for f in T U p; do gunzip -c "$REF/wallh/$f.gz" > "$WORK/ref.wallh/$f"; done
c="$WORK/wallh"
makeWallCase "$c"
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
echo "== wallh: fields at $WALLEND against OpenFOAM v2412"
compareWall "$c" || fail=1
c="$WORK/control"
makeWallCase "$c" 2.002
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
if compareWall "$c" > /dev/null; then
    echo "  wallh with the coded h slope 0.1% higher: the fields match the reference  FAILED"
    fail=1
else
    echo "  wallh with the coded h slope 0.1% higher: the fields differ from the reference, as they should"
fi
c="$WORK/forbidden.wallh"
makeWallCase "$c"
if (cd "$c" && VELA_ALLOW_SYSTEM_OPERATIONS=0 "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "  wallh with VELA_ALLOW_SYSTEM_OPERATIONS=0: ran  FAILED"
    fail=1
elif grep -q "unsupported \[coded\]" "$c/log.vela" && [ ! -d "$c/dynamicCode" ]; then
    echo "  wallh with VELA_ALLOW_SYSTEM_OPERATIONS=0: refused before compiling, as it should"
else
    echo "  wallh with VELA_ALLOW_SYSTEM_OPERATIONS=0: wrong failure  FAILED"
    tail -5 "$c/log.vela"
    fail=1
fi

[ $fail -eq 0 ] && echo "coded Function1 and PatchFunction1: match OpenFOAM 13 and v2412" ||
    { echo "coded Function1 and PatchFunction1: FAILED"; exit 1; }
