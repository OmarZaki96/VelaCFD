#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's compressibleMultiphaseVoF module (the
# form of the damBreak4phaseLaminar tutorial) where it differs from v1912's
# compressibleMultiphaseInterFoam:
#   - the phases are listed in constant/phaseProperties, each with its own
#     constant/physicalProperties.<phase>;
#   - rho = sum_i alpha_i rho_i is formed after the alpha step, the
#     temperature equation and each pressure corrector (no continuity
#     solve); ddt(rho) + div(rhoPhi) enters the momentum and temperature
#     equations as -Sp(contErr);
#   - the mixture viscosity sum_i alpha_i mu_i follows the new fractions;
#   - the compressibility schemes are div(phi,rho.<phase>) and the
#     dilatation rates are written as vDot.<phase>.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/foundationCompressibleMultiphaseVoF.
#
# Case: a closed 2-D box of 24 x 24 cells with a column of water, a layer of
# oil (rhoConst) and air (perfectGas), contact angles, surface tension and
# a heated floor; 8 steps of 0.5 ms. OpenFOAM 13 switches each phase's
# dilatation rate on pos0(alpha), so a phase that is absent from a cell
# (alpha a round-off residue of either sign, down to 1e-60) adds or drops a
# source term on the sign of that residue alone; residues below 1e-20 come
# from cancellations whose order differs between the codes. Later steps of
# this case flip such a sign (alpha 3e-8 after 9 steps, the solution
# otherwise at 1e-10), so the gate stops before.
# Must-fail control: the oil viscosity 1% higher must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_compressible_multiphase_vof_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_compressible_multiphase_vof_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_compressible_multiphase_vof_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationCompressibleMultiphaseVoF"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_COMPRESSIBLE_MULTIPHASE_VOF_TOL:-1e-9}
END_TIME=0.004
COMPARED="U p_rgh p T alpha.water alpha.oil alpha.air"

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
    lid { type wall; faces ((3 7 6 2)); }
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
solver compressibleMultiphaseVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.0005;
writeControl timeStep; writeInterval 8;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no;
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
    div(phi,rho) Gauss upwind;
    div(rhoPhi,T) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(phi,p) Gauss upwind;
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
    "alpha.*" { nSubCycles 2; cAlpha 1; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (water oil air); sigmas ((air water) 0.07 (air oil) 0.03 (water oil) 0.05);"
    } > "$c/constant/phaseProperties"
    local ph W rho Cv mu Pr
    for spec in "water 18 1000 4180 1e-3 7" "oil 160 800 2000 5e-3 60"; do
        read -r ph W rho Cv mu Pr <<< "$spec"
        { header dictionary "physicalProperties.$ph"
          echo "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo eConst;"
          echo "    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; }"
          echo "mixture { specie { molWeight $W; } equationOfState { rho $rho; }"
          echo "    thermodynamics { Cv $Cv; hf 0; } transport { mu $mu; Pr $Pr; } }"
        } > "$c/constant/physicalProperties.$ph"
    done
    { header dictionary physicalProperties.air
      echo "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst;"
      echo "    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }"
      echo "mixture { specie { molWeight 28.9; } thermodynamics { Cp 1005; hf 0; }"
      echo "    transport { mu 1.8e-05; Pr 0.7; } }"
    } > "$c/constant/physicalProperties.air"
    local fb='frontAndBack { type empty; }'
    local walls="leftWall rightWall lowerWall lid"
    # Each pair's angle is given once (OpenFOAM 13 requires the two sides to
    # agree when both give it): water-oil 80, water-air 70, oil-air 100.
    local ca w
    for ph in water oil air; do
        case $ph in
            water) ca='contactAngleProperties { oil { theta0 80; } air { theta0 70; } }' ;;
            oil) ca='contactAngleProperties { air { theta0 100; } }' ;;
            air) ca='contactAngleProperties { }' ;;
        esac
        { header volScalarField "alpha.$ph"
          echo "dimensions []; internalField uniform 0; boundaryField {"
          for w in $walls; do echo "$w { type alphaContactAngle; $ca value uniform 0; }"; done
          echo "$fb }"
        } > "$c/0/alpha.$ph"
    done
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      for w in $walls; do echo "$w { type noSlip; }"; done
      echo "$fb }"
    } > "$c/0/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      for w in $walls; do echo "$w { type fixedFluxPressure; value uniform 1e5; }"; done
      echo "$fb }"
    } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      for w in $walls; do echo "$w { type calculated; value uniform 1e5; }"; done
      echo "$fb }"
    } > "$c/0/p"
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField {"
      echo "lowerWall { type fixedValue; value uniform 340; }"
      for w in leftWall rightWall lid; do echo "$w { type zeroGradient; }"; done
      echo "$fb }"
    } > "$c/0/T"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/case
    rm -rf "${c:?}"; makeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $COMPARED; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $COMPARED; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

c=$WORK/case
rm -rf "${c:?}"; makeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
    "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
fail=0
if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $COMPARED; then echo "PASS case"; else echo "FAIL case"; fail=1; fi
for ph in water oil air; do
    [ -f "$c/$END_TIME/vDot.$ph" ] || { echo "FAIL: vDot.$ph not written"; fail=1; }
done

# Must-fail control: the oil viscosity 1% higher.
ctl=$WORK/control
rm -rf "${ctl:?}"; cp -r "$c" "$ctl"; rm -rf "${ctl:?}/$END_TIME"
sed -i 's/mu 5e-3;/mu 5.05e-3;/' "$ctl/constant/physicalProperties.oil"
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$TOL" $COMPARED > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the mixture viscosity"; fail=1
else
    echo "PASS must-fail control (oil viscosity +1%)"
fi

[ $fail = 0 ] && echo "foundationCompressibleMultiphaseVoF: all cases passed" || { echo "foundationCompressibleMultiphaseVoF: FAILED"; exit 1; }
