#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412 turbulence-model forms that a case with
# a v2412 banner selects:
#   - the wall distance of non-wall patches is the cell's (v2412 meshWave
#     ends with y.correctBoundaryConditions(); v1912 keeps the wave's face
#     distance), which kOmegaSST's F2 and inlet nut see;
#   - the vorticity-based LES deltas DeltaOmegaTilde and SLADelta;
#   - useSigma (the sigma strain where the DES model is in LES mode, Cd1
#     from Cd1Sigma) for SpalartAllmarasDDES and kOmegaSSTDDES;
#   - SpalartAllmarasIDDES `fe false`;
#   - turbulenceFields LESRegion of kOmegaSSTDDES (cells and patch values).
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed for the same cases, stored in
# tests/solvers/data/les2412 (17 digits).
#
# Case: a 3-D duct 1 x 0.5 x 0.4 (10 x 8 x 6 cells, graded), walls on four
# sides, a uniform inlet and a swirling initial velocity, pimpleFoam with 3
# steps of 0.005 s, every linear solver converged to 1e-14. Six variants:
# sst (RAS kOmegaSST), slaNoShield (SpalartAllmarasDDES, SLADelta with
# shielding false), dotSigma (SpalartAllmarasDDES, DeltaOmegaTilde,
# useSigma), sstSigma (kOmegaSSTDDES, DeltaOmegaTilde, useSigma, with
# turbulenceFields LESRegion), slaCyclic (SpalartAllmarasDDES, SLADelta,
# the z sides a cyclic pair whose faces join the neighbour average, a
# non-uniform initial nuTilda) and iddesFe (SpalartAllmarasIDDES, fe false).
# The fields at the last step must agree within 1e-8 of their largest
# reference value, and the LESRegion patch values exactly.
# Must-fail control: the sst case with a v1912 banner (the v1912 wall
# distance on the inlet) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (OpenFOAM's blockMesh and pimpleFoam).
#
# Usage: tests/solvers/les2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "les2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: les2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/les2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
T=0.015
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

# variant name: its turbulenceProperties body, function objects and fields.
variant() {
    case $1 in
        sst) TP='simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }'
             TF=''; VARS='U p k omega nut' ;;
        slaNoShield) TP='simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off;
  delta SLADelta; SLADeltaCoeffs { shielding false; } }'
             TF=''; VARS='U p nuTilda nut' ;;
        dotSigma) TP='simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off;
  SpalartAllmarasDDESCoeffs { useSigma true; } delta DeltaOmegaTilde; DeltaOmegaTildeCoeffs { } }'
             TF='LESRegion'; VARS='U p nuTilda nut turbulenceProperties:LESRegion' ;;
        sstSigma) TP='simulationType LES; LES { LESModel kOmegaSSTDDES; turbulence on; printCoeffs off;
  kOmegaSSTDDESCoeffs { useSigma true; } delta DeltaOmegaTilde; DeltaOmegaTildeCoeffs { } }'
             TF='LESRegion'; VARS='U p k omega nut turbulenceProperties:LESRegion' ;;
        slaCyclic) TP='simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off;
  delta SLADelta; SLADeltaCoeffs { } }'
             TF=''; VARS='U p nuTilda nut' ;;
        iddesFe) TP='simulationType LES; LES { LESModel SpalartAllmarasIDDES; turbulence on; printCoeffs off;
  SpalartAllmarasIDDESCoeffs { fe false; } delta IDDESDelta; }'
             TF=''; VARS='U p nuTilda nut' ;;
    esac
}
VARIANTS="sst slaNoShield dotSigma sstSigma slaCyclic iddesFe"

# makeCase dir variant version
makeCase() {
    local c=$1
    VER=$3
    variant "$2"
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary controlDict
      echo "application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $T; deltaT 0.005;"
      echo 'writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 17; writeCompression off;'
      echo 'timeFormat general; timePrecision 6; runTimeModifiable false;'
      [ -n "$TF" ] && echo "functions { tf { type turbulenceFields; libs (fieldFunctionObjects); writeControl writeTime; fields ($TF); } }"
      true; } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.4) (1 0 0.4) (1 0.5 0.4) (0 0.5 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333)) 1.5));
edges ();
boundary ( inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); } SIDES );
EOD
    } > "$c/system/blockMeshDict"
    if [ "$2" = slaCyclic ]; then
        sed -i 's/SIDES/sides1 { type cyclic; neighbourPatch sides2; faces ((0 3 2 1)); } sides2 { type cyclic; neighbourPatch sides1; faces ((4 5 6 7)); }/' "$c/system/blockMeshDict"
    else
        sed -i 's/SIDES/sides { type wall; faces ((0 3 2 1) (4 5 6 7)); }/' "$c/system/blockMeshDict"
    fi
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
    local w
    wall() {
        if [ "$v" = slaCyclic ]; then echo "  walls { type $1; $2 } sides1 { type cyclic; } sides2 { type cyclic; }"
        else echo "  walls { type $1; $2 } sides { type $1; $2 }"; fi
    }
    local v=$2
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
    case $2 in
        sst|sstSigma)
            { header volScalarField k; echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 1e-3;'
              echo 'boundaryField { inlet { type fixedValue; value uniform 1e-3; } outlet { type zeroGradient; }'
              wall fixedValue "value uniform 1e-10;"; echo '}'; } > "$c/0/k"
            { header volScalarField omega; echo 'dimensions [0 0 -1 0 0 0 0]; internalField uniform 10;'
              echo 'boundaryField { inlet { type fixedValue; value uniform 10; } outlet { type zeroGradient; }'
              wall omegaWallFunction "value uniform 10;"; echo '}'; } > "$c/0/omega" ;;
        *)
            { header volScalarField nuTilda; echo 'dimensions [0 2 -1 0 0 0 0];'
              if [ "$2" = slaCyclic ]; then
                  # Non-uniform: a uniform field leaves the TVD limiter at
                  # 0/0, where round-off decides the face weights.
                  echo 'internalField nonuniform List<scalar> 480 ('
                  python3 -c "
for c in range(480): print(repr(4e-4*(1+0.3*((c*7919)%97)/97.0)))"
                  echo ');'
              else echo 'internalField uniform 4e-4;'; fi
              echo 'boundaryField { inlet { type fixedValue; value uniform 4e-4; } outlet { type zeroGradient; }'
              wall fixedValue "value uniform 0;"; echo '}'; } > "$c/0/nuTilda" ;;
    esac
    { header volScalarField nut; echo 'dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }'
      wall nutLowReWallFunction "value uniform 0;"; echo '}'; } > "$c/0/nut"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    for v in $VARIANTS; do
        makeCase "$WORK/ref_$v" "$v" v2412
        (cd "$WORK/ref_$v" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1) ||
            { tail -30 "$WORK/ref_$v/log.pimpleFoam"; exit 1; }
        mkdir -p "$REF/$v"
        for f in $VARS; do gzip -9n -c "$WORK/ref_$v/$T/$f" > "$REF/$v/${f//:/_}.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir variant version: Vela on the case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$WORK/$1/log.blockMesh"; exit 1; }
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare dir variant: the last step within TOL (VARS of the variant).
compare() {
    variant "$2"
    mkdir -p "$WORK/ref/$2"
    local f
    for f in $VARS; do gunzip -c "$REF/$2/${f//:/_}.gz" > "$WORK/ref/$2/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/$1/$T" "$WORK/ref/$2" "$TOL" $VARS
}

for v in $VARIANTS; do
    run "$v" "$v" v2412
    echo "== $v, v2412 banner (must PASS)"
    compare "$v" "$v" || { echo "FAIL: les2412 ($v)"; exit 1; }
done
# LESRegion patch values (v2412 kOmegaSSTDDES algebra), entry by entry.
python3 - "$WORK/sstSigma/$T/turbulenceProperties:LESRegion" "$WORK/ref/sstSigma/turbulenceProperties:LESRegion" <<'PY' ||
import re, sys
def patches(path):
    s = open(path).read()
    b = s[s.index("boundaryField"):]
    return re.sub(r"\s+", " ", b[:b.rindex("}") + 1])
a, b = patches(sys.argv[1]), patches(sys.argv[2])
print("  sstSigma LESRegion patch values: %s" % ("identical" if a == b else "DIFFER"))
sys.exit(0 if a == b else 1)
PY
    { echo "FAIL: les2412 (LESRegion patch values)"; exit 1; }

run sst1912 sst v1912
echo "== sst, v1912 banner: the v1912 wall distance on the inlet (must FAIL)"
if compare sst1912 sst; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "PASS: les2412 (and its must-fail control failed as it should)"
