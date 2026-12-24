#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's geometric interface schemes for the
# phase fraction in incompressibleVoF: `div(phi,alpha) Gauss MPLIC` and
# `Gauss PLIC <scheme>` (vela/fv/mplic.hpp). In the interface cells the
# point-interpolated phase fraction is cut by the iso-surface that matches
# the cell's volume fraction (single cut, multiple cuts across the faces),
# and the cell's outflow faces take the submerged fraction of their area.
# OpenFOAM v1912, which CI installs, has no such schemes, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/multiphase/data/foundationPlic.
#
# Cases (our own closed box of 24 x 24 cells, a pool with a falling drop,
# laminar, fixed 1 ms steps):
#   mplic2d  2-D, MPLIC, 20 steps
#   mplic3d  6 cells deep, MPLIC, 10 steps
#   plic3d   6 cells deep, PLIC interfaceCompression vanLeer 1, 10 steps
#   plic2d   2-D, PLIC vanLeer, 10 steps
#   mplicRotating  2-D, MPLIC, the box rotating about its centre (solid
#            body, 20 rad/s, gravity fixed), 5 steps: the cells are cut in
#            the moved geometry
# Must-fail control: mplic2d with upwind face values must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_plic_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_plic_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_plic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPlic"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_PLIC_TOL:-1e-10}
COMPARED="U p_rgh alpha.water"
# name:scheme:cells deep:end time[:rotating]
CASES='mplic2d:MPLIC:1:0.02
mplic3d:MPLIC:6:0.01
plic3d:PLIC interfaceCompression vanLeer 1:6:0.01
plic2d:PLIC vanLeer:1:0.01
mplicRotating:MPLIC:1:0.005:rotating'

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

makeCase() {  # dir scheme nz endTime [rotating]
    local c=$1 scheme=$2 nz=$3 end=$4 motion=${5:-}
    mkdir -p "$c/0" "$c/constant" "$c/system"
    local walls="leftWall rightWall lowerWall lid" fbPatch fbField=''
    if [ "$nz" = 1 ]; then
        fbPatch='frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }'
        fbField='frontAndBack { type empty; }'
    else
        fbPatch='frontAndBack { type wall; faces ((0 3 2 1) (4 5 6 7)); }'
        walls="$walls frontAndBack"
    fi
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 0.01;
vertices ((0 0 -2) (24 0 -2) (24 24 -2) (0 24 -2) (0 0 2) (24 0 2) (24 24 2) (0 24 2));
blocks (hex (0 1 2 3 4 5 6 7) (24 24 $nz) simpleGrading (1 1 1));
boundary
(
    leftWall { type wall; faces ((0 4 7 3)); }
    rightWall { type wall; faces ((2 6 5 1)); }
    lowerWall { type wall; faces ((1 5 4 0)); }
    lid { type wall; faces ((3 7 6 2)); }
    $fbPatch
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions
(
    sphereToCell { centre (0.05 0.1 0.01); radius 0.045; fieldValues (volScalarFieldValue alpha.water 1); }
    boxToCell { box (0 0 -1) (0.24 0.03 1); fieldValues (volScalarFieldValue alpha.water 1); }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT 0.001;
writeControl runTime; writeInterval $end;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss $scheme;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
    pRefPoint (0.205 0.205 0.0001); pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties; echo "phases (water air); sigma 0.07;"; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water
      echo "viscosityModel constant; nu 1e-06; rho 1000;"
    } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air
      echo "viscosityModel constant; nu 1.48e-05; rho 1;"
    } > "$c/constant/physicalProperties.air"
    local w
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 0; boundaryField {"
      for w in $walls; do echo "$w { type zeroGradient; }"; done
      echo "$fbField }"
    } > "$c/0/alpha.water"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      for w in $walls; do echo "$w { type noSlip; }"; done
      echo "$fbField }"
    } > "$c/0/U"
    if [ "$motion" = rotating ]; then
        { header dictionary dynamicMeshDict
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction rotatingMotion;
    origin (0.12 0.12 0);
    axis (0 0 1);
    omega 20;
}
EOF
        } > "$c/constant/dynamicMeshDict"
        sed -i 's/{ type noSlip; }/{ type movingWallVelocity; value uniform (0 0 0); }/' "$c/0/U"
    fi
    local f
    for f in p_rgh p; do
        { header volScalarField $f
          echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField {"
          for w in $walls; do
              if [ $f = p_rgh ]; then echo "$w { type fixedFluxPressure; value uniform 0; }"
              else echo "$w { type calculated; value uniform 0; }"; fi
          done
          echo "$fbField }"
        } > "$c/0/$f"
    done
}

fail=0
while IFS=: read -r name scheme nz end motion; do
    c=$WORK/$name
    rm -rf "${c:?}"; makeCase "$c" "$scheme" "$nz" "$end" "$motion"
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $name"; exit 1; }
        rm -rf "${REF:?}/$name"; mkdir -p "$REF/$name"
        for f in $COMPARED; do gzip -9 -n -c "$c/$end/$f" > "$REF/$name/$f.gz"; done
        continue
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $name"; tail -20 "$c/log.vela"; exit 1; }
    ref=$WORK/ref-$name
    rm -rf "${ref:?}"; mkdir -p "$ref"
    for f in $COMPARED; do gunzip -c "$REF/$name/$f.gz" > "$ref/$f"; done
    if python3 "$FIELDS" "$c/$end" "$ref" "$TOL" $COMPARED; then echo "PASS $name"; else echo "FAIL $name"; fail=1; fi
done <<< "$CASES"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# Must-fail control: the drop case with upwind face values.
ctl=$WORK/control
rm -rf "${ctl:?}"; makeCase "$ctl" upwind 1 0.02
(cd "$ctl" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
    "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if python3 "$FIELDS" "$ctl/0.02" "$WORK/ref-mplic2d" "$TOL" $COMPARED > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the MPLIC face values"; fail=1
else
    echo "PASS must-fail control (upwind)"
fi

[ $fail = 0 ] && echo "foundationPlic: all cases passed" || { echo "foundationPlic: FAILED"; exit 1; }
