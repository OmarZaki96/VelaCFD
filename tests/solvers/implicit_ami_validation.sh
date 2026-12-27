#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's implicit cyclicAMI coupling
# (`useImplicit true` on both sides of the couple in the p field): the
# pressure equation is solved as one matrix in which every AMI overlap
# (source face i, target face j) is a face between their cells with
# coefficient w_ij times the source face's coefficient, instead of an
# interface the solver updates explicitly. OpenFOAM v1912, which CI
# installs, has no such option, so the results are compared with what
# OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/implicitAMI (17 digits).
#
# Case: two blocks side by side, (0..1) x (0..1) with 2 x 5 cells and
# (1..2) x (0..1) with 3 x 7 cells, coupled by a non-conformal cyclicAMI
# pair at x = 1; inlet at x = 0 (U (1 0 0)), outlet at x = 2 (p 0),
# walls top and bottom, 2-D. pimpleFoam, laminar, 3 steps of 0.05 s,
# every linear solver converged to 1e-14. The mesh is made by
# `vela blockMesh`. U, p and phi (internal faces and the AMI patches)
# must agree within 1e-8 of their largest reference value.
#
# A fully converged implicit solve has the same answer as the explicit
# coupling, so the must-fail control checks that the implicit matrix is
# the one solved: with the pressure solver stopped after 2 PCG
# iterations, useImplicit true and false must give different p.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/implicit_ami_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "implicit_ami_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: implicit_ami_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/implicitAMI"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir implicit pSolverTail: the case with useImplicit <implicit>
# and the p solver entry's tolerance part.
makeCase() {
    local c=$1 implicit=$2 ptol=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.15; deltaT 0.05;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 0 0) (2 0 0) (2 1 0) (1 1 0) (1 0 0.1) (2 0 0.1) (2 1 0.1) (1 1 0.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (2 5 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (3 7 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((9 10 14 13)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (8 12 13 9) (11 10 14 15)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
    AMI1 { type cyclicAMI; neighbourPatch AMI2; transform noOrdering; faces ((1 2 6 5)); }
    AMI2 { type cyclicAMI; neighbourPatch AMI1; transform noOrdering; faces ((8 12 15 11)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U);
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOD
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; $ptol }
    "(p|pcorr)Final" { \$p; }
    "U" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "UFinal" { \$U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'
      echo 'boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }'
      echo '  walls { type noSlip; } frontAndBack { type empty; } "AMI.*" { type cyclicAMI; value uniform (0 0 0); } }'; } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; }'
      echo "  frontAndBack { type empty; } \"AMI.*\" { type cyclicAMI; useImplicit $implicit; value uniform 0; } }"; } > "$c/0/p"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

FIELDS_LIST="U p phi"
TIMES="0.05 0.1 0.15"
TIGHT="tolerance 1e-14; relTol 0; maxIter 5000;"
LOOSE="tolerance 0; relTol 0; minIter 2; maxIter 2;"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" true "$TIGHT"
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name implicit ptol
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# AMI patch values of a surfaceScalarField within TOL of the reference.
patchFlux() {
    python3 - "$1" "$2" "$TOL" <<'PY'
import re, sys
def patches(path):
    s = open(path).read()
    s = s[s.index("boundaryField"):]
    out = {}
    for name in ("AMI1", "AMI2"):
        blk = s[s.index(name):]
        blk = blk[:blk.index("}")]
        m = re.search(r"value\s+nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\)", blk)
        out[name] = [float(x) for x in m.group(1).split()]
    return out
a, b = patches(sys.argv[1]), patches(sys.argv[2])
tol = float(sys.argv[3])
ok = True
for k in a:
    ref = max(abs(x) for x in b[k])
    d = max(abs(x - y) for x, y in zip(a[k], b[k])) / ref if len(a[k]) == len(b[k]) else 1.0
    print("    phi %s: %.3e" % (k, d))
    ok = ok and d <= tol
sys.exit(0 if ok else 1)
PY
}

run implicit true "$TIGHT"
echo "== useImplicit true against OpenFOAM v2412 (must PASS)"
ok=0
for t in $TIMES; do
    mkdir -p "$WORK/ref/$t"
    for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/implicit/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
    patchFlux "$WORK/implicit/$t/phi" "$WORK/ref/$t/phi" || ok=1
done
[ "$ok" = 0 ] || { echo "FAIL: implicitAMI"; exit 1; }

run partialImplicit true "$LOOSE"
run partialExplicit false "$LOOSE"
echo "== two PCG iterations, useImplicit true against false (must FAIL)"
if python3 "$FIELDS" "$WORK/partialImplicit/0.05" "$WORK/partialExplicit/0.05" 1e-6 p; then
    echo "FAIL: the must-fail control (implicit and explicit coupling give the same p) passed"
    exit 1
fi
echo "PASS: implicitAMI (and its must-fail control failed as it should)"
