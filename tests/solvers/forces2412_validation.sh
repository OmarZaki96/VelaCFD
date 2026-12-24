#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 forces and forceCoeffs function
# objects (a case with a v2412 banner), rewritten after v1912: the sums in
# a coordinate system (CofR, a coordinateSystem with an axes rotation,
# forceCoeffs' liftDir/dragDir axes), force.dat and moment.dat with
# unbracketed "total_x total_y total_z" headers and space-separated
# components, files written at write times (writeControl writeTime), and
# coefficient.dat with the coefficients sorted by name or the selected
# `coefficients`. OpenFOAM v1912, which CI installs, writes the v1912
# layout, so the files are compared with what OpenFOAM v2412 wrote for the
# same case, stored in tests/solvers/data/forces2412.
#
# Case: the les2412 duct (10 x 8 x 6 cells), laminar pimpleFoam, 5 steps
# of 0.005 s, written every 2 steps. Numbers must agree within 1e-9 of the
# largest value of their row, headers exactly. Must-fail control: the same
# case with a v1912 banner (v1912 layout).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/forces2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "forces2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: forces2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/forces2412"
COMPARE="$HERE/../functionObjects/compare_postprocessing.py"
TOL=1e-9
T=0.025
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
    banner "$VER"
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir version
makeCase() {
    local c=$1
    VER=$2
    TP='simulationType laminar;'
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary controlDict
      echo "application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $T; deltaT 0.005;"
      echo 'writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 12; writeCompression off;'
      echo 'timeFormat general; timePrecision 6; runTimeModifiable false;'
      cat <<'EOF'
functions {
 f1 { type forces; libs (forces); patches (walls sides); rho rhoInf; rhoInf 1.2; CofR (0.5 0.25 0.2); }
 f2 { type forces; libs (forces); patches (walls); rho rhoInf; rhoInf 1; writeControl writeTime;
   coordinateSystem { origin (0.1 0.2 0); rotation { type axes; e3 (0 0.2 1); e1 (1 1 0); } } }
 c1 { type forceCoeffs; libs (forces); patches (walls sides); rho rhoInf; rhoInf 1; CofR (0.5 0.25 0.2);
   liftDir (0 1 0); dragDir (1 0 0); pitchAxis (0 0 1); magUInf 1; lRef 0.1; Aref 0.01; }
 c2 { type forceCoeffs; libs (forces); patches (sides); rho rhoInf; rhoInf 1.1; CofR (0.4 0.2 0.1);
   liftDir (0.1 1 0); dragDir (1 -0.1 0.2); magUInf 2; lRef 0.3; Aref 0.02; coefficients (Cd Cl CmPitch Cs(f));
   writeControl writeTime; }
}
EOF
      } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.4) (1 0 0.4) (1 0.5 0.4) (0 0.5 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333)) 1.5));
edges ();
boundary ( inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); } SIDES );
EOD
    } > "$c/system/blockMeshDict"
    sed -i 's/SIDES/sides { type wall; faces ((0 3 2 1) (4 5 6 7)); }/' "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,nuTilda) Gauss limitedLinear 1;
 div(phi,k) Gauss limitedLinear 1; div(phi,omega) Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; } wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers { "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } "(p|pcorr)Final" { $p; }
 "(U|nuTilda|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|nuTilda|k|omega)Final" { $U; } }
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "$TP"; } > "$c/constant/turbulenceProperties"
    wall() { echo "  walls { type $1; $2 } sides { type $1; $2 }"; }
    { header volVectorField U; echo 'dimensions [0 1 -1 0 0 0 0];'; echo 'internalField nonuniform List<vector> 480 ('
      python3 -c "
import math
for k in range(6):
  for j in range(8):
    for i in range(10):
      x=(i+.5)/10; y=(j+.5)/8; z=(k+.5)/6
      print('(%r %r %r)'%(1+0.3*math.sin(5*y+2*z), 0.2*math.sin(3*z+x), 0.25*math.cos(4*y+3*x)))"
      echo ');'
      echo 'boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }'
      wall noSlip; echo '}'; } > "$c/0/U"
    { header volScalarField p; echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      wall zeroGradient; echo '}'; } > "$c/0/p"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1) ||
        { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    mkdir -p "$REF"
    cp -r "$WORK/ref/postProcessing" "$REF/"
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir version [vela options]: Vela on the case.
run() {
    makeCase "$WORK/$1" "$2"
    local d=$1
    shift 2
    (cd "$WORK/$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$WORK/$d/log.blockMesh"; exit 1; }
    (cd "$WORK/$d" && "$BUILD/vela" "$@" -case . > log.vela 2>&1) || { tail -30 "$WORK/$d/log.vela"; exit 1; }
}

run v2412 v2412 -strict
echo "== v2412 banner (must PASS)"
python3 "$COMPARE" "$WORK/v2412" "$REF" "$TOL" || { echo "FAIL: forces2412"; exit 1; }
# (v1912 does not read coordinateSystem rotations or coefficients: not strict)
run v1912 v1912
echo "== v1912 banner, v1912 layout (must FAIL)"
if python3 "$COMPARE" "$WORK/v1912" "$REF" "$TOL" > "$WORK/control.txt"; then
    echo "FAIL: the must-fail control (v1912 banner) passed"
    exit 1
fi
echo "PASS: forces2412 (and its must-fail control failed as it should)"
