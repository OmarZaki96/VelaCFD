#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the blendingFactor function object on a DEShybrid
# convection scheme (OpenFOAM's blendedSchemeBase path): the face factor
# sigma of DEShybrid, reduced to the cells by its minimum over internal,
# coupled and uncoupled boundary faces (fvc::cellReduce). Boundary faces
# carry the factor of the patch values of grad(U), nut, nu and the LES
# delta, whose uncoupled patches keep SMALL, so the cells along walls,
# inlets and outlets take sigmaMin (or 0.003375 where grad(U) vanishes).
# OpenFOAM v2412 writes the minimum; v1912 writes 1 - minimum. The cell
# counts of postProcessing/<name>/0/blendingFactor.dat (scheme 1, scheme 2,
# blended, tolerance 1e-3) are compared too.
#
# Case: a channel 2 x 0.5 x 0.1 (40 x 16 x 2 cells, graded towards both
# walls) with a circular-arc bump on the lower wall, cyclic front and back,
# non-uniform start fields, pimpleFoam with SpalartAllmarasDDES (delta
# maxDeltaxyz), DEShybrid linear / linearUpwind, 3 steps of 0.002 s, every
# linear solver converged to 1e-14. Two references:
#  - OpenFOAM v1912, run live (CI's OpenFOAM);
#  - OpenFOAM v2412, stored in tests/solvers/data/desBlendingFactor2412
#    (17 digits; MAKE_REFERENCE=1 with v2412 sourced rewrites it);
#  - OpenFOAM v2306 (blendingFactor(U) only), stored in
#    tests/solvers/data/desBlendingFactor2306 (MAKE_REFERENCE=2306).
# U, p, nuTilda, nut and blendingFactor(U) must agree within 1e-8 of their
# largest reference value. Must-fail control: the v2412 case run with the
# v1912 banner (1 - minimum) must FAIL against the v2412 reference.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/solvers/des_blending_factor_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "des_blending_factor_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: des_blending_factor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/desBlendingFactor2412"
REF2306="$HERE/data/desBlendingFactor2306"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

# banner version: the header that sets the dialect.
banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir version mesher: the case, its mesh made by `mesher`.
makeCase() {
    local c=$1 ver=$2 mesher=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.006; deltaT 0.002;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
libs (turbulenceModelSchemes);
functions
{
    blend { type blendingFactor; libs (fieldFunctionObjects); field U; writeControl timeStep; writeInterval 1; }
}
EOD
    } > "$c/system/controlDict"
    { banner "$ver"; header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (2 0 0) (2 0.5 0) (0 0.5 0) (0 0 0.1) (2 0 0.1) (2 0.5 0.1) (0 0.5 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (40 16 2) simpleGrading (1 ((0.5 0.5 6) (0.5 0.5 0.1667)) 1));
edges (arc 0 1 (1 0.12 0) arc 4 5 (1 0.12 0.1));
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 front { type cyclic; neighbourPatch back; faces ((0 3 2 1)); }
 back { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner "$ver"; header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none;
    div(phi,U) Gauss DEShybrid linear linearUpwind grad(U) delta 0.65 1 1 0 1 1;
    div(phi,nuTilda) Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { banner "$ver"; header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { banner "$ver"; header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { banner "$ver"; header dictionary turbulenceProperties
      echo 'simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off;'
      echo '  delta maxDeltaxyz; maxDeltaxyzCoeffs { deltaCoeff 2; } }'; } > "$c/constant/turbulenceProperties"
    # Non-uniform start fields by cell index (blockMesh numbers i fastest).
    python3 - "$c/0" <<'PY'
import math, sys
d = sys.argv[1]
nx, ny, nz = 40, 16, 2
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
def vals(f):
    return "%d\n(\n%s\n)" % (nx * ny * nz, "\n".join(f(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)))
s = lambda i, j, k: math.sin(0.37 * i + 0.5 + 0.8 * k) * math.cos(0.61 * j + 0.2)
U = vals(lambda i, j, k: "(%r %r %r)" % (1.0 + 0.2 * s(i, j, k), 0.05 * math.sin(0.23 * i * j + 0.4),
                                        0.03 * math.cos(0.3 * i + 1.1 * k)))
p = vals(lambda i, j, k: "%r" % (0.1 * math.cos(0.29 * i - 0.17 * j + 0.4 * k)))
nt = vals(lambda i, j, k: "%r" % (3e-4 * (1.2 + math.sin(0.43 * i + 0.5 * k) * math.sin(0.71 * j + 0.3))))
cyc = " front { type cyclic; } back { type cyclic; }"
with open(d + "/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField nonuniform List<vector> " + U + ";\n"
            "boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }\n"
            "  walls { type noSlip; }" + cyc + " }\n")
with open(d + "/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") + "internalField nonuniform List<scalar> " + p + ";\n"
            "boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }\n"
            "  walls { type zeroGradient; }" + cyc + " }\n")
with open(d + "/nuTilda", "w") as f:
    f.write(head("volScalarField", "nuTilda", "[0 2 -1 0 0 0 0]") + "internalField nonuniform List<scalar> " + nt + ";\n"
            "boundaryField { inlet { type fixedValue; value uniform 3e-4; } outlet { type zeroGradient; }\n"
            "  walls { type fixedValue; value uniform 0; }" + cyc + " }\n")
with open(d + "/nut", "w") as f:
    f.write(head("volScalarField", "nut", "[0 2 -1 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }\n"
            "  walls { type nutUSpaldingWallFunction; value uniform 0; tolerance 1e-9; }" + cyc + " }\n")
PY
    if [ "$mesher" = openfoam ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    fi
}

FIELDS_LIST="U p nuTilda nut blendingFactor(U)"
TIMES="0.002 0.004 0.006"

if [ "${MAKE_REFERENCE:-}" = 2306 ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2306 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2306 openfoam
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "${REF2306:?}"
    mkdir -p "${REF2306}"
    for t in $TIMES; do
        mkdir -p "${REF2306}/$t"
        gzip -9n -c "$WORK/ref/$t/blendingFactor(U)" > "${REF2306}/$t/blendingFactor(U).gz"
    done
    cp "$WORK/ref/postProcessing/blend/0/blendingFactor.dat" "${REF2306}/blendingFactor.dat"
    echo "reference written to ${REF2306}"
    exit 0
fi
if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412 openfoam
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    cp "$WORK/ref/postProcessing/blend/0/blendingFactor.dat" "$REF/blendingFactor.dat"
    echo "reference written to $REF"
    exit 0
fi

command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }

# Ubuntu's OpenFOAM v1912 aborts reading function objects (dictionary::
# digest() fails on its SHA1 stream): preload a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

# vela name version: Vela on that case.
vela() {
    makeCase "$WORK/$1" "$2" vela
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name refdir: every time and field within TOL, and the counts.
compare() {
    local ok=0 t
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$1/$t" "$2/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    if ! diff <(grep -v '^#' "$WORK/$1/postProcessing/blend/0/blendingFactor.dat" | awk '{print $2, $3, $4}') \
              <(grep -v '^#' "$2/blendingFactor.dat" | awk '{print $2, $3, $4}'); then
        echo "  blendingFactor.dat cell counts differ"
        ok=1
    fi
    return $ok
}

# OpenFOAM v1912, live.
makeCase "$WORK/of1912" v1912 openfoam
(cd "$WORK/of1912" && LD_PRELOAD="$PRELOAD" pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/of1912/log.pimpleFoam"; exit 1; }
cp "$WORK/of1912/postProcessing/blend/0/blendingFactor.dat" "$WORK/of1912/blendingFactor.dat"
vela v1912 v1912
echo "== v1912: 1 - minimum face factor (must PASS)"
compare v1912 "$WORK/of1912" || { echo "FAIL: desBlendingFactor (v1912)"; exit 1; }

# OpenFOAM v2412, stored.
mkdir -p "$WORK/ref2412"
cp "$REF/blendingFactor.dat" "$WORK/ref2412/"
for t in $TIMES; do
    mkdir -p "$WORK/ref2412/$t"
    for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref2412/$t/$f"; done
done
vela v2412 v2412
echo "== v2412: minimum face factor (must PASS)"
compare v2412 "$WORK/ref2412" || { echo "FAIL: desBlendingFactor (v2412)"; exit 1; }
echo "== v1912 form against the v2412 reference (must FAIL)"
if compare v1912 "$WORK/ref2412"; then
    echo "FAIL: the must-fail control (v1912 form against v2412) passed"
    exit 1
fi
# OpenFOAM v2306, stored (blendingFactor(U) and the counts only): the
# minimum (from v2206) over the internal faces only (fvc::cellReduce takes
# the boundary faces from v2412).
mkdir -p "$WORK/ref2306"
cp "${REF2306}/blendingFactor.dat" "$WORK/ref2306/"
for t in $TIMES; do
    mkdir -p "$WORK/ref2306/$t"
    gunzip -c "${REF2306}/$t/blendingFactor(U).gz" > "$WORK/ref2306/$t/blendingFactor(U)"
done
vela v2306 v2306
echo "== v2306: minimum over the internal faces (must PASS)"
FIELDS_LIST="blendingFactor(U)" compare v2306 "$WORK/ref2306" || { echo "FAIL: desBlendingFactor (v2306)"; exit 1; }
echo "PASS: desBlendingFactor (and its must-fail control failed as it should)"
