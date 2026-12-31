#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's relaxed snGrad scheme (relaxedSnGrad), as in the v2412
# nonOrthogonalChannel tutorial ("Gauss linear limited relaxed 0.33" for
# the pressure laplacian): the explicit non-orthogonal correction is
# relax*correction + (1 - relax)*(previous unrelaxed correction), relax
# being the field relaxation factor snGrad(p) (a quoted keyword, found by
# its text as OpenFOAM's hashed lookup does), and limited acts on the
# relaxed correction. simpleFoam runs 12 iterations (converged solvers)
# on one skewed, graded block; the pressure laplacian is "limited relaxed
# 0.5" and snGradSchemes default is "relaxed" (fvc::snGrad, the wall
# shear stress). U, p and phi against OpenFOAM v2412's, stored in
# tests/solvers/data/relaxedSnGrad2412, to 1e-9 of each field's largest
# value.
# Must-fail control: snGrad(p) 1 (no relaxation) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/relaxed_sngrad2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "relaxed_sngrad2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: relaxed_sngrad2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/relaxedSnGrad2412"
TOL=${VELA_RELAXED_SNGRAD_TOL:-1e-9}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <snGrad(p) factor>
    local c=$1 r=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0.25 0) (1.6 1 0) (0.5 0.9 0) (0 0 0.1) (1 0.3 0.12) (1.6 1 0.1) (0.5 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 2) simpleGrading (1.4 0.6 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<'X'
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 12; deltaT 1;
writeControl timeStep; writeInterval 12; writeFormat ascii; writePrecision 17;
functions
{
    wss { type wallShearStress; libs (fieldFunctionObjects); patches (walls); writeToFile no; log no; }
}
X
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; laplacian((1|A(U)),p) Gauss linear limited relaxed 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default relaxed; }
X
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<X
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    fields { p 0.3; "snGrad(p)" $r; snGrad(U) 0.6; }
    equations { U 0.7; }
}
X
    } > "$c/system/fvSolution"
    { hdr dictionary transportProperties; echo "transportModel Newtonian; nu 0.01;"; } > "$c/constant/transportProperties"
    { hdr dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
    { hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0.2 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
}
X
    } > "$c/0/U"
    { hdr volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } }
X
    } > "$c/0/p"
}

FIELDS="U p phi wallShearStress"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0.4
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FIELDS; do cp "$of/12/$f" "$REF/$f"; done
    echo "references written to $REF"
    exit 0
fi

# Every number after "internalField" and in boundaryField values, within
# TOL of the field's largest reference magnitude.
compareFields() {  # <vela time dir>
    python3 - "$1" "$REF" "$TOL" $FIELDS <<'PY'
import os, re, sys
num = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
def values(p):
    if not os.path.exists(p):
        return None
    s = open(p).read()
    s = s[s.index('internalField'):]
    s = re.sub(r'List<\w+>', ' ', s)
    return [float(x) for x in num.findall(s)]
d, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
bad = False
for f in sys.argv[4:]:
    a, r = values(os.path.join(d, f)), values(os.path.join(ref, f))
    if a is None or len(a) != len(r):
        print(f"  {f}: {'missing' if a is None else len(a)} numbers, reference {len(r)}  FAILED")
        bad = True
        continue
    top = max([1e-300] + [abs(v) for v in r])
    worst = max([0.0] + [abs(x - y) for x, y in zip(a, r)]) / top
    print(f"  {f}: {worst:.3e} of max  {'ok' if worst <= tol else 'FAILED'}")
    bad |= worst > tol
sys.exit(1 if bad else 0)
PY
}

run() {  # <dir> <factor>
    makeCase "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.simpleFoam 2>&1) ||
        { echo "vela failed (see $1)"; tail -5 "$1/log.simpleFoam"; return 1; }
}

echo "relaxed snGrad (v2412):"
run "$WORK/vela" 0.4
compareFields "$WORK/vela/12" || { echo "relaxed snGrad: FAILED"; exit 1; }

echo "must-fail control (snGrad(p) 1):"
run "$WORK/control" 1
if compareFields "$WORK/control/12"; then
    echo "control unexpectedly passed"
    exit 1
fi
echo "control failed as required"
echo "relaxed snGrad: PASSED"
