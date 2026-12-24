#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of gradients of fields that coded function objects make
# (OpenFOAM v2412's skewnessCavity calcGrad pattern), run by
# `postProcess -constant` without -func: the controlDict functions execute
# once at time "constant", reading no fields.
# The code copies mesh().C() (cells and the face centres of the non-empty
# patches, isA<emptyFvPatchField<vector>> skipping empty ones) into its own
# field Cc, takes fvc::grad(Cc) with the grad(Cc) scheme of fvSchemes and
# writes it (a volTensorField), then writes
# error = 100 (mag(grad(Cc)) - sqrt(2))/sqrt(2) (dimensionless: the division
# of fields divides their dimensions). readFields then reads error, which
# did not exist when the function objects were made, and fieldMinMax and
# volFieldValue report it.
#
# Case: a skewed 2-D block (6x6 cells, walls around, empty front and back).
# Run with Gauss linear and with leastSquares.
# Checked: grad(Cc) and error against the stored v2412 values (relative
# 1e-12) with their class and dimensions, and the fieldMinMax and
# volFieldValue files (identical; time column 0).
# Must-fail control: the leastSquares run against the stored Gauss linear
# values, which differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/coded/v2412_code_field_grad_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_code_field_grad_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_code_field_grad_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412CodeFieldGrad"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

setup() {  # <dir> <grad scheme>
    local d=$1 scheme=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant"
    { header dictionary controlDict; cat <<'X'
application     scalarTransportFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  14;
timePrecision   6;
runTimeModifiable false;
functions
{
    gradOfCentres
    {
        name            gradOfCentres;
        type            coded;
        libs            (utilityFunctionObjects);
        writeControl    timeStep;
        codeInclude
        #{
            #include "emptyFvPatchField.H"
        #};
        codeExecute
        #{
            const volVectorField& C = mesh().C();
            volVectorField Cc
            (
                IOobject("Cc", mesh().time().timeName(), mesh(), IOobject::NO_READ),
                mesh(),
                dimensionedVector(dimless/dimLength, Zero)
            );
            Cc.primitiveFieldRef() = C.primitiveField();
            auto& bf = Cc.boundaryFieldRef();
            forAll(bf, patchi)
            {
                fvPatchVectorField& pf = bf[patchi];
                if (!isA<emptyFvPatchField<vector>>(pf))
                {
                    pf == C.boundaryField()[patchi];
                }
            }
            tmp<volTensorField> gradC = fvc::grad(Cc);
            gradC->write();
            volScalarField error
            (
                IOobject("error", mesh().time().timeName(), mesh(), IOobject::NO_READ),
                mesh(),
                dimensionedScalar(dimless, Zero)
            );
            const dimensionedScalar root2(dimless/sqr(dimLength), Foam::sqrt(2.0));
            error = scalar(100)*(mag(gradC) - root2)/root2;
            error.write();
        #};
    }
    readError
    {
        type            readFields;
        libs            (fieldFunctionObjects);
        fields          (error);
    }
    minMax
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        fields          (error);
    }
    average
    {
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        fields          (error);
        operation       average;
        regionType      all;
        writeFields     false;
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (1 0.25 0) (1.3 1.1 0) (0.2 0.9 0) (0 0 0.1) (1 0.25 0.1) (1.3 1.1 0.1) (0.2 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (6 6 1) simpleGrading (2 0.5 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<X
ddtSchemes { default Euler; }
gradSchemes { default $scheme; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; printf 'solvers {}\n'; } > "$d/system/fvSolution"
}

# class, dimensions, then the cell values (one per line, components
# separated by blanks).
values() {
    python3 - "$1" <<'PY'
import re, sys
t = open(sys.argv[1]).read()
print(re.search(r"class\s+(\S+);", t).group(1), " ".join(re.search(r"dimensions\s+(\[[^]]*\])", t).group(1).split()))
m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", t)
n = int(m.group(1)); body = t[m.end():]
if body.lstrip().startswith("("):
    print("\n".join(" ".join(v.split()) for v in re.findall(r"\(([^()]*)\)", body)[:n]))
else:
    print("\n".join(body.split(")")[0].split()[:n]))
PY
}

declare -a SCHEMES=("Gauss linear" "leastSquares")
declare -a TAGS=(gaussLinear leastSquares)

if [ -n "${MAKE_REFERENCE:-}" ]; then
    mkdir -p "$REF"
    for i in 0 1; do
        d="$WORK/ref/${TAGS[$i]}"
        setup "$d" "${SCHEMES[$i]}"
        (cd "$d" && blockMesh > log.blockMesh 2>&1 && postProcess -constant > log.postProcess 2>&1)
        values "$d/constant/grad(Cc)" | gzip -n > "$REF/${TAGS[$i]}.gradCc.gz"
        values "$d/constant/error" | gzip -n > "$REF/${TAGS[$i]}.error.gz"
        cp "$d/postProcessing/minMax/0/fieldMinMax.dat" "$REF/${TAGS[$i]}.fieldMinMax.dat"
        cp "$d/postProcessing/average/0/volFieldValue.dat" "$REF/${TAGS[$i]}.volFieldValue.dat"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # <reference .gz> <vela values>
    python3 - "$1" "$2" <<'PY'
import gzip, sys
a = gzip.open(sys.argv[1], "rt").read().split("\n")
b = open(sys.argv[2]).read().split("\n")
if a[0] != b[0]:
    print("  class/dimensions:", b[0], "instead of", a[0]); sys.exit(1)
x = [[float(v) for v in l.split()] for l in a[1:] if l]
y = [[float(v) for v in l.split()] for l in b[1:] if l]
if len(x) != len(y):
    print("  %d values instead of %d" % (len(y), len(x))); sys.exit(1)
m = max(abs(v) for l in x for v in l)
d = max(abs(p - q) for l, k in zip(x, y) for p, q in zip(l, k)) / m
print("  max |diff| / max |value| = %.3g" % d)
sys.exit(0 if d < 1e-12 else 1)
PY
}

fail=0
for i in 0 1; do
    tag=${TAGS[$i]}
    d="$WORK/vela/$tag"
    setup "$d" "${SCHEMES[$i]}"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" postProcess -constant > log.vela 2>&1) ||
        { echo "vela postProcess failed ($tag)"; tail -20 "$d/log.vela"; exit 1; }
    echo "== $tag: grad(Cc) of the code's own field, and error"
    for f in gradCc error; do
        file=$([ "$f" = gradCc ] && echo "grad(Cc)" || echo error)
        values "$d/constant/$file" > "$d/$f.txt"
        echo "  $file:"
        compare "$REF/$tag.$f.gz" "$d/$f.txt" || fail=1
    done
    echo "== $tag: readFields + fieldMinMax + volFieldValue"
    for f in fieldMinMax volFieldValue; do
        dir=$([ "$f" = fieldMinMax ] && echo minMax || echo average)
        if diff "$REF/$tag.$f.dat" "$d/postProcessing/$dir/0/$f.dat"; then
            echo "  $f.dat identical to OpenFOAM v2412"
        else
            echo "  $f.dat differs from OpenFOAM v2412"; fail=1
        fi
    done
done

echo "== must-fail control: leastSquares against the stored Gauss linear gradient"
if compare "$REF/gaussLinear.gradCc.gz" "$WORK/vela/leastSquares/gradCc.txt" > /dev/null; then
    echo "  must-fail control: PASSED, so the gate cannot see the grad scheme"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== passed"
