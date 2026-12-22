#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 Spalart-Allmaras DES family that a
# case with a v2412 banner selects: v2412 builds SpalartAllmarasDES/DDES on
# SpalartAllmarasBase, where the ft2 trip term is a switch (off by
# default; v1912 always has it), and its turbulenceFields function object
# writes the DES fields fd (the DDES shielding function) and LESRegion.
# OpenFOAM v1912, which CI installs, has neither, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/des2412 (17 digits).
#
# Case: a 2-D channel 1 x 0.5 (24 x 12 cells, graded towards both walls)
# with a uniform inlet at 1 m/s, pimpleFoam with SpalartAllmarasDDES
# (delta cubeRootVol) and nutLowReWallFunction walls, 3 steps of 0.005 s,
# every linear solver converged to 1e-14; turbulenceFields (fd LESRegion)
# at every step. U, p, nuTilda, nut, fd and LESRegion (cells and patch
# values) must agree within 1e-8 of their largest reference value.
# Must-fail control: the same case with a v1912 banner (the v1912 model,
# ft2 always on; no turbulenceFields, which v1912 lacks) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/des2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "des2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: des2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/des2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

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

# makeCase dir version: the case with the banner of that release.
makeCase() {
    local c=$1 ver=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.015; deltaT 0.005;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
      if [ "$ver" = v2412 ]; then
          echo 'functions { turbulenceFields1 { type turbulenceFields; libs (fieldFunctionObjects); writeControl writeTime; fields (fd LESRegion); } }'
      fi
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.05) (1 0 0.05) (1 0.5 0.05) (0 0.5 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (24 12 1) simpleGrading (1 ((0.5 0.5 4) (0.5 0.5 0.25)) 1));
edges ();
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,nuTilda) Gauss limitedLinear 1;
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo 'simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off; delta cubeRootVol;'
      echo '  cubeRootVolCoeffs { deltaCoeff 1; } }'; } > "$c/constant/turbulenceProperties"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (1 0 0);'
      echo 'boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }'
      echo '  walls { type noSlip; } frontAndBack { type empty; } }'; } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      echo '  walls { type zeroGradient; } frontAndBack { type empty; } }'; } > "$c/0/p"
    { header volScalarField nuTilda
      echo 'dimensions [0 2 -1 0 0 0 0]; internalField uniform 4e-5;'
      echo 'boundaryField { inlet { type fixedValue; value uniform 4e-5; } outlet { type zeroGradient; }'
      echo '  walls { type fixedValue; value uniform 0; } frontAndBack { type empty; } }'; } > "$c/0/nuTilda"
    { header volScalarField nut
      echo 'dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }'
      echo '  walls { type nutLowReWallFunction; value uniform 0; } frontAndBack { type empty; } }'; } > "$c/0/nut"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

FIELDS_LIST="U p nuTilda nut turbulenceProperties:fd turbulenceProperties:LESRegion"
TIMES="0.005 0.01 0.015"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name version: Vela on the case with that banner.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name fields...: every stored time and the given fields within TOL.
compare() {
    local ok=0 t f c=$1
    shift
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        python3 "$FIELDS" "$WORK/$c/$t" "$WORK/ref/$t" "$TOL" "$@" || ok=1
    done
    return $ok
}

run v2412 v2412
echo "== v2412 banner (must PASS)"
# shellcheck disable=SC2086
compare v2412 $FIELDS_LIST || { echo "FAIL: des2412"; exit 1; }
# The patch values of fd and LESRegion, entry by entry.
for t in $TIMES; do
    for f in turbulenceProperties:fd turbulenceProperties:LESRegion; do
        python3 - "$WORK/v2412/$t/$f" "$WORK/ref/$t/$f" <<'PY' || { echo "FAIL: des2412 ($t/$f patch values)"; exit 1; }
import re, sys
def patches(path):
    s = open(path).read()
    b = s[s.index("boundaryField"):]
    return re.sub(r"\s+", " ", b[:b.rindex("}") + 1])
a, b = patches(sys.argv[1]), patches(sys.argv[2])
print("  %s patch values: %s" % (sys.argv[1].split("/")[-1], "identical" if a == b else "DIFFER"))
sys.exit(0 if a == b else 1)
PY
    done
done
run v1912 v1912
echo "== v1912 banner, v1912 SpalartAllmarasDDES with ft2 (must FAIL)"
if compare v1912 U p nuTilda nut; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "PASS: des2412 (and its must-fail control failed as it should)"
