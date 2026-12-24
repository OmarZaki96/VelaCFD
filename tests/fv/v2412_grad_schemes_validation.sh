#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the gradient schemes of OpenFOAM v2412's skewnessCavity
# tutorial: iterativeGauss, faceLimited and faceMDLimited (v2412), Gauss
# pointLinear, and cellMDLimited, cellLimited and the face limiters over
# those base schemes.
# A coded function object (run by `postProcess -constant`) copies the cell
# and patch face centres into a vector field Cc, builds the scalar
# s = Cc.x^2 Cc.y + 3 Cc.y^2 from it, and writes fvc::grad(Cc) and
# fvc::grad(s) with the fvSchemes default scheme.
#
# Case: a skewed, graded 2-D block (8x8 cells, walls around, empty front and
# back), so linear fields have gradient errors the limiters act on.
# Checked: both gradients against stored OpenFOAM v2412 values (relative
# 1e-12) with their class and dimensions, for each scheme. Limiter
# coefficients 1 and 0.5 (OpenFOAM widens the vector faceLimited bounds on
# the owner side only).
# Must-fail control: the faceLimited run against the stored Gauss linear
# values, which differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/fv/v2412_grad_schemes_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_grad_schemes_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_grad_schemes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412GradSchemes"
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
    grads
    {
        name            grads;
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
                if (!isA<emptyFvPatchField<vector>>(bf[patchi]))
                {
                    bf[patchi] == C.boundaryField()[patchi];
                }
            }
            volScalarField s
            (
                IOobject("s", mesh().time().timeName(), mesh(), IOobject::NO_READ),
                mesh(),
                dimensionedScalar(dimless, Zero)
            );
            s.primitiveFieldRef() =
                sqr(Cc.primitiveField().component(0))*Cc.primitiveField().component(1)
              + 3*sqr(Cc.primitiveField().component(1));
            auto& sb = s.boundaryFieldRef();
            forAll(sb, patchi)
            {
                if (!isA<emptyFvPatchField<scalar>>(sb[patchi]))
                {
                    const vectorField& cb = C.boundaryField()[patchi];
                    sb[patchi] == sqr(cb.component(0))*cb.component(1) + 3*sqr(cb.component(1));
                }
            }
            tmp<volTensorField> gradCc = fvc::grad(Cc);
            gradCc->write();
            tmp<volVectorField> grads = fvc::grad(s);
            grads->write();
        #};
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (1 0.25 0) (1.3 1.1 0) (0.2 0.9 0) (0 0 0.1) (1 0.25 0.1) (1.3 1.1 0.1) (0.2 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (8 8 1) simpleGrading (3 0.4 1));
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

declare -a SCHEMES=(
    "Gauss linear"
    "Gauss pointLinear"
    "iterativeGauss linear 3"
    "faceLimited Gauss linear 1"
    "faceLimited Gauss linear 0.5"
    "faceLimited iterativeGauss linear 2 1"
    "faceMDLimited Gauss linear 1"
    "faceMDLimited leastSquares 0.5"
    "faceMDLimited Gauss pointLinear 0.5"
    "cellMDLimited iterativeGauss linear 2 0.5"
    "cellLimited Gauss pointLinear 1"
)
declare -a TAGS=(gaussLinear pointLinear iterativeGauss3 faceLimited faceLimitedHalf faceLimitedIterative
    faceMDLimited faceMDLimitedLeastSquares faceMDLimitedPointLinear cellMDLimitedIterative cellLimitedPointLinear)

if [ -n "${MAKE_REFERENCE:-}" ]; then
    mkdir -p "$REF"
    for i in "${!TAGS[@]}"; do
        d="$WORK/ref/${TAGS[$i]}"
        setup "$d" "${SCHEMES[$i]}"
        (cd "$d" && blockMesh > log.blockMesh 2>&1 && postProcess -constant > log.postProcess 2>&1)
        values "$d/constant/grad(Cc)" | gzip -n > "$REF/${TAGS[$i]}.gradCc.gz"
        values "$d/constant/grad(s)" | gzip -n > "$REF/${TAGS[$i]}.grads.gz"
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
for i in "${!TAGS[@]}"; do
    tag=${TAGS[$i]}
    d="$WORK/vela/$tag"
    setup "$d" "${SCHEMES[$i]}"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" postProcess -constant > log.vela 2>&1) ||
        { echo "vela postProcess failed ($tag)"; tail -20 "$d/log.vela"; exit 1; }
    echo "== ${SCHEMES[$i]}"
    for f in gradCc grads; do
        file=$([ "$f" = gradCc ] && echo "grad(Cc)" || echo "grad(s)")
        values "$d/constant/$file" > "$d/$f.txt"
        echo "  $file:"
        compare "$REF/$tag.$f.gz" "$d/$f.txt" || fail=1
    done
done

echo "== must-fail control: faceLimited against the stored Gauss linear gradient"
if compare "$REF/gaussLinear.gradCc.gz" "$WORK/vela/faceLimited/gradCc.txt" > /dev/null; then
    echo "  must-fail control: PASSED, so the gate cannot see the limiter"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== passed"
