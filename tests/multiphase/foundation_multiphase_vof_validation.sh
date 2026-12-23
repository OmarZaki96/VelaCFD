#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleMultiphaseVoF module (the
# form of the damBreak4phase tutorial) where it differs from v1912's
# multiphaseInterFoam:
#   - the alpha sub-cycles are a Function1 of the interface Courant number
#     (`nSubCycles polynomial (0 2);`, ceil of its value each step);
#   - every phase is limited by OpenFOAM 13's MULES limiter with the MULES
#     controls of the alpha solver;
#   - the momentum transport model is not validated at the start, so the
#     first step uses nut as read (here 0, with k-epsilon).
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/foundationMultiphaseVoF.
#
# Case: a 2-D box of 24 x 24 cells with a column of water, a layer of oil
# and air, contact angles on the walls, k-epsilon and an adjustable time
# step (maxCo 1.2); 0.12 s, the later steps with 2 or 3 alpha sub-cycles. The
# run stops in the last step that ends within half a step of 0.12 s; its
# time is stored with the reference (file `time`).
# Must-fail control: nSubCycles 1 must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_multiphase_vof_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_multiphase_vof_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_multiphase_vof_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMultiphaseVoF"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MULTIPHASE_VOF_TOL:-1e-9}
END_TIME=0.12
COMPARED="U p_rgh alpha.water alpha.oil alpha.air k epsilon nut"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

makeCase() {  # dir
    local c=$1
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ((0 0 -0.5) (24 0 -0.5) (24 24 -0.5) (0 24 -0.5) (0 0 0.5) (24 0 0.5) (24 24 0.5) (0 24 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (24 24 1) simpleGrading (1 1 1));
boundary
(
    leftWall { type wall; faces ((0 4 7 3)); }
    rightWall { type wall; faces ((2 6 5 1)); }
    lowerWall { type wall; faces ((1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues (volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0 volScalarFieldValue alpha.oil 0);
regions
(
    boxToCell { box (0 0 -1) (0.08 0.16 1);
        fieldValues (volScalarFieldValue alpha.water 1 volScalarFieldValue alpha.oil 0 volScalarFieldValue alpha.air 0); }
    boxToCell { box (0.08 0 -1) (0.24 0.04 1);
        fieldValues (volScalarFieldValue alpha.water 0 volScalarFieldValue alpha.oil 1 volScalarFieldValue alpha.air 0); }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleMultiphaseVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.0005;
writeControl runTime; writeInterval $END_TIME;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep yes; maxCo 1.2; maxAlphaCo 1.2; maxDeltaT 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss upwind;
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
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
    "alpha.*" { nSubCycles polynomial (0 2); cAlpha 1; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType RAS; RAS { model kEpsilon; turbulence on; }"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (water oil air); sigmas ((air water) 0.07 (air oil) 0.03 (water oil) 0.05);"
    } > "$c/constant/phaseProperties"
    local ph nu rho
    for spec in "water 1e-06 1000" "oil 5e-06 800" "air 1.48e-05 1"; do
        read -r ph nu rho <<< "$spec"
        { header dictionary "physicalProperties.$ph"
          echo "viscosityModel constant; nu $nu; rho $rho;"
        } > "$c/constant/physicalProperties.$ph"
    done
    local fb='frontAndBack { type empty; }'
    # Each pair's angle is given once (OpenFOAM 13 requires the two sides to
    # agree when both give it): water-oil 80, water-air 70, oil-air 100.
    local ca
    for ph in water oil air; do
        case $ph in
            water) ca='contactAngleProperties { oil { theta0 80; } air { theta0 70; } }' ;;
            oil) ca='contactAngleProperties { air { theta0 100; } }' ;;
            air) ca='contactAngleProperties { }' ;;
        esac
        { header volScalarField "alpha.$ph"
          echo "dimensions []; internalField uniform 0; boundaryField {"
          for w in leftWall rightWall lowerWall; do echo "$w { type alphaContactAngle; $ca value uniform 0; }"; done
          echo "atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; } $fb }"
        } > "$c/0/alpha.$ph"
    done
    sed -i 's/atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }/atmosphere { type inletOutlet; inletValue uniform 1; value uniform 1; }/' "$c/0/alpha.air"
    local walls='leftWall { type noSlip; } rightWall { type noSlip; } lowerWall { type noSlip; }'
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { $walls"
      echo "atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); } $fb }"
    } > "$c/0/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField {"
      for w in leftWall rightWall lowerWall; do echo "$w { type fixedFluxPressure; value uniform 0; }"; done
      echo "atmosphere { type prghTotalPressure; p0 uniform 0; value uniform 0; } $fb }"
    } > "$c/0/p_rgh"
    local f t w0
    for spec in "k kqRWallFunction 0.01 [0 2 -2 0 0 0 0]" "epsilon epsilonWallFunction 0.01 [0 2 -3 0 0 0 0]"; do
        read -r f t w0 dims <<< "$spec"
        { header volScalarField "$f"
          echo "dimensions $dims; internalField uniform $w0; boundaryField {"
          for w in leftWall rightWall lowerWall; do echo "$w { type $t; value uniform $w0; }"; done
          echo "atmosphere { type inletOutlet; inletValue uniform $w0; value uniform $w0; } $fb }"
        } > "$c/0/$f"
    done
    { header volScalarField nut
      echo "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0; boundaryField {"
      for w in leftWall rightWall lowerWall; do echo "$w { type nutkWallFunction; value uniform 0; }"; done
      echo "atmosphere { type calculated; value uniform 0; } $fb }"
    } > "$c/0/nut"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/case
    rm -rf "${c:?}"; makeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    last=$(cd "$c" && ls -d 0.* | sort -g | tail -1)
    echo "$last" > "$REF/time"
    for f in $COMPARED; do gzip -9 -n -c "$c/$last/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

ref=$WORK/ref
LAST=$(cat "$REF/time")
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $COMPARED; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

c=$WORK/case
rm -rf "${c:?}"; makeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
    "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
fail=0
if python3 "$FIELDS" "$c/$LAST" "$ref" "$TOL" $COMPARED; then echo "PASS case"; else echo "FAIL case"; fail=1; fi

# Must-fail control: one alpha sub-cycle in every step.
ctl=$WORK/control
rm -rf "${ctl:?}"; cp -r "$c" "$ctl"; rm -rf "${ctl:?}"/0.*
sed -i 's/nSubCycles polynomial (0 2);/nSubCycles 1;/' "$ctl/system/fvSolution"
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
ctlLast=$(cd "$ctl" && ls -d 0.* | sort -g | tail -1)
if python3 "$FIELDS" "$ctl/$ctlLast" "$ref" "$TOL" $COMPARED > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the alpha sub-cycles"; fail=1
else
    echo "PASS must-fail control (nSubCycles 1)"
fi

[ $fail = 0 ] && echo "foundationMultiphaseVoF: all cases passed" || { echo "foundationMultiphaseVoF: FAILED"; exit 1; }
