#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 compressibleVoF regions in foamMultiRun
# (the form of the multiRegion/CHT/VoFcoolingCylinder2D tutorial):
#   - controlDict regionSolvers { fluid compressibleVoF; solid solid; } runs
#     the two-phase region by the module's stages in foamMultiRun's order
#     (all regions' phase fractions, momentum, the temperatures repeated
#     nEnergyCorrectors times, then the pressure correctors);
#   - coupledTemperature walls see the region's kappaEff = sum_i alpha_i
#     (kappa_i + rho_i Cp_i nut) on the coupled faces;
#   - with two incompressible phases (liquid water and rhoConst air)
#     OpenFOAM 13's phase-fraction equation has no sources and no
#     divergence term (compressibleVoF::divergent() is false);
#   - OpenFOAM 13's rhoConst enthalpy carries the flow work p/rho (h =
#     Cp (T - Tstd) + p/rho), so the air's internal energy does not depend
#     on the pressure.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamMultiRun computed for it, stored
# gzipped in tests/cht/data/foundationVoFRegion.
#
# Case: a 2-D tank of 20 x 16 cells, water below air with a tilted surface,
# open to the atmosphere at the top, on a heated solid floor of 20 x 4
# cells (heatSource fvModel); 10 steps of 0.5 ms. The liquid's
# temperature-dependent density makes the two codes differ at 1e-9 (as
# foundationCompressibleVoF's liquid case).
# Function objects (system/functions) of each region: patchAverage of the
# liquid region's coupled-wall T (run by the compressibleVoF region) and
# the solid's residuals(e) (its energy solves); headers and rows exactly,
# numbers within TABLE_TOL.
# Must-fail control: the floor's conductivity 1% higher must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, splitMeshRegions,
# setFields, foamMultiRun) rewrites the stored reference.
#
# Usage: tests/cht/foundation_vof_region_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_region_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_region_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFRegion"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_VOF_REGION_TOL:-1e-8}
END_TIME=0.005
FLUID="U p_rgh p T alpha.water"
SOLID="T"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

# The mesh, split into its regions.
makeMesh() {  # dir
    local c=$1
    mkdir -p "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.002;
vertices
(
    (0 0 -0.25) (20 0 -0.25) (20 4 -0.25) (0 4 -0.25)
    (0 0 0.25) (20 0 0.25) (20 4 0.25) (0 4 0.25)
    (20 20 -0.25) (0 20 -0.25) (20 20 0.25) (0 20 0.25)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) solid (20 4 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) fluid (20 16 1) simpleGrading (1 1 1)
);
boundary
(
    floor { type wall; faces ((1 5 4 0)); }
    solidSides { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    fluidSides { type wall; faces ((3 7 11 9) (8 10 6 2)); }
    atmosphere { type patch; faces ((9 11 10 8)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      echo "application foamMultiRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1;"
    } > "$c/system/controlDict"
}

writeCase() {  # dir (the split mesh in place)
    local c=$1 f
    rm -rf "$c/0"; mkdir -p "$c/0/fluid" "$c/0/solid" "$c/system/fluid" "$c/system/solid"
    { header dictionary controlDict
      cat <<EOF
regionSolvers { fluid compressibleVoF; solid solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.0005;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      echo "#includeFunc patchAverage(name=floorT, region=fluid, patch=fluid_to_solid, field=T)"
      echo "#includeFunc residuals(region=solid, e)"
    } > "$c/system/functions"
    { header dictionary fvSolution
      echo "PIMPLE { nOuterCorrectors 1; nEnergyCorrectors 2; }"
    } > "$c/system/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(alphaRhoPhi,e) Gauss limitedLinear 1;
    div(alphaRhoPhi,T) Gauss upwind;
    div(rhoPhi,K) Gauss limitedLinear 1;
    div(phi,p) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fluid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 2; nSubCycles 1; MULESCorr yes; MULES { nIter 5; }
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fluid/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions
(
    rotatedBoxToCell { origin (0 0.0153 -1); i (0.04 0.0071 0); j (0 0.03 0); k (0 0 2);
        fieldValues (volScalarFieldValue alpha.water 1); }
);
EOF
    } > "$c/system/fluid/setFieldsDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/solid/fvSchemes"
    { header dictionary fvSolution
      echo "solvers { \"e.*\" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; } }"
      echo "PIMPLE { nNonOrthogonalCorrectors 0; }"
    } > "$c/system/solid/fvSolution"

    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/fluid/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/fluid/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (water air); sigma { type liquidProperties; phase water; }"
    } > "$c/constant/fluid/phaseProperties"
    { header dictionary physicalProperties.water
      echo "thermoType { type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy; }"
      echo "mixture { H2O; }"
    } > "$c/constant/fluid/physicalProperties.water"
    { header dictionary physicalProperties.air
      echo "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst;"
      echo "    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; }"
      echo "mixture { specie { molWeight 28.9; } equationOfState { rho 1; }"
      echo "    thermodynamics { Cp 1007; hf 0; } transport { mu 1.84e-05; Pr 0.7; } }"
    } > "$c/constant/fluid/physicalProperties.air"
    { header dictionary physicalProperties
      echo "thermoType constSolidThermo;"
      echo "rho { type uniform; value 2000; } Cv { type uniform; value 100; } kappa { type uniform; value 10; }"
    } > "$c/constant/solid/physicalProperties"
    { header dictionary fvModels
      echo "floorHeat { type heatSource; cellZone all; q 2e7; }"
    } > "$c/constant/solid/fvModels"

    local fb='frontAndBack { type empty; }'
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 0; boundaryField {"
      echo "fluidSides { type zeroGradient; } fluid_to_solid { type zeroGradient; }"
      echo "atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; } $fb }"
    } > "$c/0/fluid/alpha.water"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      echo "fluidSides { type noSlip; } fluid_to_solid { type noSlip; }"
      echo "atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); } $fb }"
    } > "$c/0/fluid/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "fluidSides { type fixedFluxPressure; value uniform 1e5; }"
      echo "fluid_to_solid { type fixedFluxPressure; value uniform 1e5; }"
      echo "atmosphere { type prghTotalPressure; p0 uniform 1e5; value uniform 1e5; } $fb }"
    } > "$c/0/fluid/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "fluidSides { type calculated; value uniform 1e5; } fluid_to_solid { type calculated; value uniform 1e5; }"
      echo "atmosphere { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/fluid/p"
    for f in T T.water T.air; do
        { header volScalarField "$f"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField {"
          if [ "$f" = T ]; then
              echo "fluid_to_solid { type coupledTemperature; value uniform 300; }"
          else
              echo "fluid_to_solid { type calculated; value uniform 300; }"
          fi
          echo "fluidSides { type zeroGradient; }"
          echo "atmosphere { type inletOutlet; inletValue uniform 300; value uniform 300; } $fb }"
        } > "$c/0/fluid/$f"
    done
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 330; boundaryField {"
      echo "solid_to_fluid { type coupledTemperature; value uniform 330; }"
      echo "floor { type zeroGradient; } solidSides { type zeroGradient; } $fb }"
    } > "$c/0/solid/T"
}

FLOOR_T="fluid/floorT/0/surfaceFieldValue.dat"
SOLID_RES="solid/residuals(e,region=solid)/0/residuals.dat"
TABLE_TOL=1e-6

# A function-object table against its reference: headers, N/A and the row
# count exactly, numbers within a relative TABLE_TOL.
compareTable() {  # file reference.gz
    python3 - "$1" "$2" "$TABLE_TOL" <<'PY'
import gzip, sys
a = open(sys.argv[1]).read().splitlines()
b = gzip.open(sys.argv[2], "rt").read().splitlines()
tol = float(sys.argv[3])
if len(a) != len(b): sys.exit("%s: %d lines, OpenFOAM 13 %d" % (sys.argv[1], len(a), len(b)))
d = 0.0
for x, y in zip(a, b):
    if x.startswith("#") or y.startswith("#"):
        if x != y: sys.exit("header differs:\n%s\n%s" % (x, y))
        continue
    tx, ty = x.split(), y.split()
    if len(tx) != len(ty): sys.exit("row differs:\n%s\n%s" % (x, y))
    for p, q in zip(tx, ty):
        try:
            fp, fq = float(p), float(q)
        except ValueError:
            if p != q: sys.exit("row differs:\n%s\n%s" % (x, y))
            continue
        d = max(d, abs(fp - fq) / max(abs(fq), 1e-300))
print("%s: %d lines, largest relative difference %.3g" % (sys.argv[1].split("/postProcessing/")[1], len(a), d))
sys.exit(0 if d < tol else 1)
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF/fluid" "$REF/solid"
    c=$WORK/case
    rm -rf "${c:?}"; makeMesh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZones -overwrite > log.split 2>&1) ||
        { echo "OpenFOAM meshing failed"; exit 1; }
    writeCase "$c"
    (cd "$c" && setFields -region fluid > log.setFields 2>&1 && foamMultiRun > log.foamMultiRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $FLUID; do gzip -9 -n -c "$c/$END_TIME/fluid/$f" > "$REF/fluid/$f.gz"; done
    for f in $SOLID; do gzip -9 -n -c "$c/$END_TIME/solid/$f" > "$REF/solid/$f.gz"; done
    gzip -9 -n -c "$c/postProcessing/$FLOOR_T" > "$REF/floorT.dat.gz"
    gzip -9 -n -c "$c/postProcessing/$SOLID_RES" > "$REF/solidResiduals.dat.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref/fluid" "$ref/solid"
for f in $FLUID; do gunzip -c "$REF/fluid/$f.gz" > "$ref/fluid/$f"; done
for f in $SOLID; do gunzip -c "$REF/solid/$f.gz" > "$ref/solid/$f"; done

c=$WORK/case
rm -rf "${c:?}"; makeMesh "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" splitMeshRegions -cellZones -overwrite > log.split 2>&1) || { echo "vela meshing failed"; exit 1; }
writeCase "$c"
(cd "$c" && "$BUILD/vela" setFields -region fluid > log.setFields 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
compare() {  # dir
    python3 "$FIELDS" "$1/$END_TIME/fluid" "$ref/fluid" "$TOL" $FLUID &&
        python3 "$FIELDS" "$1/$END_TIME/solid" "$ref/solid" "$TOL" $SOLID
}
fail=0
if compare "$c"; then echo "PASS case"; else echo "FAIL case"; fail=1; fi
if compareTable "$c/postProcessing/$FLOOR_T" "$REF/floorT.dat.gz" &&
    compareTable "$c/postProcessing/$SOLID_RES" "$REF/solidResiduals.dat.gz"; then
    echo "PASS region function objects"
else
    echo "FAIL region function objects"; fail=1
fi

# Must-fail control: the floor's conductivity 1% higher.
ctl=$WORK/control
rm -rf "${ctl:?}"; cp -r "$c" "$ctl"; rm -rf "${ctl:?}/$END_TIME"
sed -i 's/kappa { type uniform; value 10; }/kappa { type uniform; value 10.1; }/' "$ctl/constant/solid/physicalProperties"
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the coupled walls"; fail=1
else
    echo "PASS must-fail control (floor kappa +1%)"
fi

[ $fail = 0 ] && echo "foundationVoFRegion: all cases passed" || { echo "foundationVoFRegion: FAILED"; exit 1; }
