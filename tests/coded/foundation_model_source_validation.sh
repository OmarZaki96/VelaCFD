#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's fvModel source fields as function objects
# see them (the tutorial incompressibleFluid/moodyChart).
# OpenFOAM 13's semiImplicitSource makes its explicit source a temporary
# <model><field>Su (cell values per unit volume, zero outside the
# selection); listed in controlDict's cacheTemporaryObjects, it is kept for
# the function objects: a coded function object finds it with
# lookupObject<volVectorField::Internal>("gradPUSu"), and writeObjects
# (gradPUSu) writes it under "tmp<gradPUSu>" (class
# volVectorField::Internal).
#
# Case: a 2-D channel (1x8 cells, cyclic in x, walls top and bottom),
# laminar incompressibleFluid, steady; a semiImplicitSource named gradP on U
# whose explicit part is a coded Function1 of time, 6 10^(t-7) in x; 3 steps.
# A coded function object writes the source's first cell value every step;
# writeObjects(gradPUSu) writes the field.
# Checked: the function object's values against the stored OpenFOAM 13 ones
# (exact), and the written tmp<gradPUSu> against OpenFOAM 13's (values,
# class, dimensions).
# Must-fail control: the model named gradQ (its field is gradQUSu, not
# cached), which the function object cannot find.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/coded/foundation_model_source_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_model_source_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_model_source_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationModelSource"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

# setup <dir> <model name>
setup() {
    local d=$1 model=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<'X'
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  10;
timePrecision   6;
runTimeModifiable false;
cacheTemporaryObjects (gradPUSu);
functions
{
    gradPValue
    {
        libs            ("libutilityFunctionObjects.so");
        type            coded;
        executeAtStart  no;
        writeControl    timeStep;
        writeInterval   1;
        codeInclude
        #{
            #include "volFields.H"
            #include "OFstream.H"
            #include "OSspecific.H"
            #include "fvModels.H"
        #};
        codeOptions
        #{
            -I$(LIB_SRC)/finiteVolume/lnInclude
        #};
        codeData
        #{
            autoPtr<OFstream> file;
        #};
        codeRead
        #{
            fileName dir(mesh().time().globalPath()/"postProcessing"/name());
            mkDir(dir);
            file = new OFstream(dir/"data");
        #};
        codeWrite
        #{
            const volVectorField::Internal& Su =
                mesh().lookupObject<volVectorField::Internal>("gradPUSu");
            file()<< mesh().time().userTimeValue() << tab << Su[0].x() << tab << Su[7].x() << endl;
        #};
    }
    holdup
    {
        // aeratedStirredTankMRF's gasHoldup: a volField times a cell
        // scalarField (mesh().V()) is a cell field.
        libs            ("libutilityFunctionObjects.so");
        type            coded;
        executeAtStart  no;
        writeControl    timeStep;
        writeInterval   1;
        codeInclude
        #{
            #include "volFields.H"
            #include "OFstream.H"
            #include "OSspecific.H"
        #};
        codeData
        #{
            autoPtr<OFstream> file;
        #};
        codeRead
        #{
            fileName dir(mesh().time().globalPath()/"postProcessing"/name());
            mkDir(dir);
            file = new OFstream(dir/"data");
        #};
        codeWrite
        #{
            const volVectorField& U = mesh().lookupObject<volVectorField>("U");
            const scalarField& V = mesh().V();
            const volScalarField magU(mag(U)/dimensionedScalar(dimVelocity, 1));
            const scalar h =
                gSum(neg(magU - 1e30)*magU*V)/gSum(neg(magU - 1e30)*V);
            file()<< mesh().time().userTimeValue() << tab << h << endl;
        #};
    }
    writeSource
    {
        type            writeObjects;
        libs            ("libutilityFunctionObjects.so");
        objects         (gradPUSu);
        writeControl    writeTime;
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (0.1 0 0) (0.1 1 0) (0 1 0) (0 0 0.1) (0.1 0 0.1) (0.1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (1 8 1) simpleGrading (1 1 1));
boundary
(
    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "(U|pFinal|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 1;
    nNonOrthogonalCorrectors 0;
    pRefCell 0;
    pRefValue 0;
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
X
    } > "$d/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-5;\n'; } \
        > "$d/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$d/constant/momentumTransport"
    { header dictionary fvModels; cat <<X
$model
{
    type            semiImplicitSource;
    cellZone        all;
    volumeMode      specific;
    sources
    {
        U
        {
            explicit
            {
                type coded;
                name $model;
                code
                #{
                    return vector(6*pow(10, x - 7), 0, 0);
                #};
            }
            implicit 0;
        }
    }
}
X
    } > "$d/constant/fvModels"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/U"
    { header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/p"
}

# Values of the written tmp<gradPUSu> (one triple per line) plus its class
# and dimensions.
sourceFile() {
    python3 - "$1" <<'PY'
import re, sys
t = open(sys.argv[1]).read()
cls = re.search(r"class\s+(\S+);", t).group(1)
dims = re.search(r"dimensions\s+(\[[^]]*\])", t).group(1)
v = re.search(r"\nvalue\s+(.*?);", t, re.S).group(1)
print(cls, " ".join(dims.split()), " ".join(v.split()))
PY
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    setup "$WORK/ref" gradP
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    mkdir -p "$REF"
    cp "$WORK/ref/postProcessing/gradPValue/data" "$REF/gradPValue.dat"
    cp "$WORK/ref/postProcessing/holdup/data" "$REF/holdup.dat"
    for t in 1 2 3; do sourceFile "$WORK/ref/$t/tmp<gradPUSu>"; done > "$REF/source.txt"
    echo "reference written to $REF"
    exit 0
fi

fail=0
run() {  # <dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1)
}
setup "$WORK/vela" gradP
run "$WORK/vela" || { echo "vela failed"; tail -20 "$WORK/vela/log.vela"; exit 1; }
echo "== coded function object weighting a field by the cell volumes"
if diff "$REF/holdup.dat" "$WORK/vela/postProcessing/holdup/data"; then
    echo "  identical to OpenFOAM 13"
else
    echo "  differs from OpenFOAM 13"; fail=1
fi
echo "== coded function object reading gradPUSu"
if diff "$REF/gradPValue.dat" "$WORK/vela/postProcessing/gradPValue/data"; then
    echo "  identical to OpenFOAM 13"
else
    echo "  differs from OpenFOAM 13"; fail=1
fi
echo "== writeObjects(gradPUSu)"
for t in 1 2 3; do
    f="$WORK/vela/$t/tmp<gradPUSu>"
    [ -f "$f" ] || { echo "  $t: tmp<gradPUSu> not written"; fail=1; continue; }
    sourceFile "$f"
done > "$WORK/vela/source.txt"
if diff "$REF/source.txt" "$WORK/vela/source.txt"; then
    echo "  identical to OpenFOAM 13 (class, dimensions, values)"
else
    echo "  differs from OpenFOAM 13"; fail=1
fi

echo "== must-fail control: the model named gradQ"
setup "$WORK/control" gradQ
if run "$WORK/control" && diff -q "$REF/gradPValue.dat" "$WORK/control/postProcessing/gradPValue/data" > /dev/null; then
    echo "  must-fail control: PASSED, so the gate cannot see the source field's name"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== passed"
