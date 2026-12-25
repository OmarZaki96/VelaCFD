#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2606's gradient-scheme change: v2606's
# cellLimited computes its base gradient in place, which iterativeGauss does
# not override, so `cellLimited iterativeGauss linear N k` is
# `cellLimited Gauss linear k` in v2606 (v2412 iterates). cellMDLimited and
# the face limiters keep the iterations. The case and coded function object
# are those of v2606_grad_schemes_validation.sh (a skewed, graded 8x8 block;
# fvc::grad of the cell centres and of a cubic scalar, written by
# `postProcess -constant`), with a v2606 banner.
# Checked against stored OpenFOAM v2606 (2606.0~rc2) values, relative 1e-12.
# Must-fail control: the same case with a v2412 banner, which iterates.
#
# Second part: v2606 also updates a cached gradient in place, so a bare
# iterativeGauss gradient listed in fvSolution `cache` iterates only when
# first computed. scalarTransportFoam on the same block (linearUpwind with
# a cached iterativeGauss grad(T), 4 time steps) against stored v2606 T;
# must-fail control: the same run without the cache, which differs.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/fv/v2606_grad_schemes_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2606_grad_schemes_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_grad_schemes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2606GradSchemes"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

VERSION=v2606
header() {  # <class> <object>
    printf '/*  | \\\\    /   O peration     | Version:  %s                                 |  */\n' "$VERSION"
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
    "cellLimited iterativeGauss linear 3 1"
    "cellLimited iterativeGauss linear 2 0.5"
    "cellMDLimited iterativeGauss linear 2 0.5"
    "faceLimited iterativeGauss linear 2 1"
    "iterativeGauss linear 3"
)
declare -a TAGS=(cellLimitedIterative cellLimitedIterativeHalf cellMDLimitedIterative faceLimitedIterative iterativeGauss3)

# transport <dir> <cache yes|no>: scalarTransportFoam on the block, T
# advected with linearUpwind of an iterativeGauss grad(T).
transport() {
    local d=$1 cache=$2
    setup "$d" "iterativeGauss linear 2"
    { header dictionary controlDict; cat <<'X'
application     scalarTransportFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.2;
deltaT          0.05;
writeControl    timeStep;
writeInterval   4;
writeFormat     ascii;
writePrecision  17;
timePrecision   6;
runTimeModifiable false;
X
    } > "$d/system/controlDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default iterativeGauss linear 2; }
divSchemes { default none; div(phi,T) Gauss linearUpwind grad(T); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
X
      [ "$cache" = yes ] && echo 'cache { grad(T); }'; } > "$d/system/fvSolution"
    { header dictionary transportProperties; echo 'DT 0.01;'; } > "$d/constant/transportProperties"
    mkdir -p "$d/0"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0.3 0);
boundaryField { walls { type fixedValue; value uniform (1 0.3 0); } frontAndBack { type empty; } }
X
    } > "$d/0/U"
    { header volScalarField T; printf 'dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> 64\n(\n'
      python3 -c 'import math; print("\n".join("%.17g" % (1 + math.sin(0.7 * i) + 0.01 * i * i) for i in range(64)))'
      printf ')\n;\nboundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }\n'; } > "$d/0/T"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    mkdir -p "$REF"
    d="$WORK/ref/transport"
    transport "$d" yes
    (cd "$d" && blockMesh > log.blockMesh 2>&1 && scalarTransportFoam > log.run 2>&1)
    values "$d/0.2/T" | gzip -n > "$REF/transportCached.T.gz"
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

echo "== scalarTransportFoam with a cached iterativeGauss grad(T)"
for c in yes no; do
    d="$WORK/vela/transport-$c"
    transport "$d" $c
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela scalarTransportFoam failed (cache $c)"; tail -20 "$d/log.vela"; exit 1; }
    values "$d/0.2/T" > "$d/T.txt"
done
echo "  T:"
compare "$REF/transportCached.T.gz" "$WORK/vela/transport-yes/T.txt" || fail=1
if compare "$REF/transportCached.T.gz" "$WORK/vela/transport-no/T.txt" > /dev/null; then
    echo "  must-fail control (no cache): PASSED, so the gate cannot see the cache rule"; fail=1
else
    echo "  must-fail control (no cache): detected (as required)"
fi

echo "== must-fail control: cellLimited iterativeGauss with a v2412 banner (iterates)"
VERSION=v2412
d="$WORK/vela/control"
setup "$d" "${SCHEMES[0]}"
(cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" postProcess -constant > log.vela 2>&1) ||
    { echo "vela postProcess failed (control)"; tail -20 "$d/log.vela"; exit 1; }
values "$d/constant/grad(Cc)" > "$d/gradCc.txt"
if compare "$REF/cellLimitedIterative.gradCc.gz" "$d/gradCc.txt" > /dev/null; then
    echo "  must-fail control: PASSED, so the gate cannot see the v2606 rule"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== passed"
