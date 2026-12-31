#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM Foundation (OpenFOAM 13) compressibleVoF cases
# (`solver compressibleVoF;` with constant/phaseProperties and
# physicalProperties.<phase>). OpenFOAM v1912, which CI installs, has no
# such solver (its compressibleInterFoam differs: per-phase continuity
# errors, the Cv-weighted temperature equation, OpenFOAM 13's MULES limiter
# and interfaceCompression scheme, viscous stress form), so the cases are
# compared with results OpenFOAM 13's foamRun computed for the same cases,
# stored gzipped in tests/multiphase/data/foundationCompressibleVoF.
#
# Cases (2-D column of water with a high-pressure hot gas bubble, after the
# depthCharge2D tutorial):
#   perfectFluid  20 x 40 cells, water perfectFluid/eConst, air
#                 perfectGas/hConst, sigma 0.07, interfaceCompression
#                 vanLeer 1, 3 alpha sub-cycles, nOuter 3, 10 steps
#   bound         the same with a `bound` fvConstraint on p (min 1e5,
#                 which clips the top of the column), 5 steps
#   liquid        40 x 80 cells, water from the H2O liquidProperties
#                 (properties liquid) with the liquid's sigma(T), 1 step
#   adaptive      liquid with adjustTimeStep (maxCo 0.5) and writes every
#                 1 ms: the 13 time steps must equal OpenFOAM 13's exactly.
#                 (The fields are not compared: OpenFOAM 13 itself gives
#                 1e-3 differences after 13 steps when its own pressure
#                 tolerance changes from 1e-14 to 1e-15, from pos(alpha) in
#                 the pressure equation on 1e-22 phase fractions.)
#   moving        perfectFluid in a tank that rocks about the z axis
#                 (solidBody oscillatingRotatingMotion, movingWallVelocity
#                 walls), correctPhi off: OpenFOAM 13's mesh-motion forms
#                 (relative fluxes, the mesh flux in the phases'
#                 compressibility, absolute fluxes in the energy
#                 equation), 2 steps. The rotated points agree with
#                 OpenFOAM 13's to round-off (4e-16), which the
#                 pressurised bubble amplifies to 5e-10 in U after 2 steps
#                 (about tenfold per step), so the case is compared to
#                 MOVING_TOL. (With correctPhi VelaCFD is 5e-9 off OpenFOAM
#                 13 per step, not yet explained.)
#   damping       perfectFluid with kEpsilon (wall functions) and OpenFOAM
#                 13's compressible::VoFTurbulenceDamping (delta 1e-3):
#                 epsilon gains interfaceFraction C2 (alpha1 rho1 nu1^2 +
#                 alpha2 rho2 nu2^2) k/delta^4, 5 steps (k, epsilon too)
#   porosity      perfectFluid with a porosityForce fvModel (DarcyForchheimer,
#                 rotated anisotropic d and f) on the upper half of the
#                 column: the resistance takes the mixture rho and rho nu =
#                 alpha1 mu1 + alpha2 mu2 (OpenFOAM 13 DarcyForchheimer in
#                 force units) and the temperature equation its work
#                 U & (source & U), 5 steps
#   atmosphere    damping with the top wall an open `atmosphere` patch
#                 (prghTotalPressure p0 1e5 without a value entry,
#                 pressureInletOutletVelocity, inletOutlet): the first
#                 pressure corrector takes p_rgh_0 after the conditions
#                 update (OpenFOAM 13's fvm::ddt(p_rgh) updates them), so
#                 the open patch's density follows only that step's
#                 pressure change; one outer corrector, p_rgh not set by
#                 setFields (it would write the updated value), 2 steps
#                 (k, epsilon too; from the third step the outflow through
#                 the open patch turns round-off into 1e-6)
# Refiner (3-D, as OpenFOAM 13 refines only 3-D meshes): perfectFluid in a
# 10 x 20 x 5 box with the refiner on alpha.water (maxRefinement 2), 26
# steps (20 refinements, then the first unrefinement), compared on the
# refined mesh (compare_refined.py) with the refinement history. OpenFOAM
# 13's rules: the moving-mesh forms (Uf), divU0 formed before each change
# and mapped, the flux of the mapped Uf made to that divergence after it,
# and the mapped rAU, phase densities, mixture density and kinetic energy
# K (an unrefined cell's K is the mean of its parts', not 0.5 |U|^2).
# OpenFOAM 13 against itself with its points moved by 1e-12 of their size
# differs there by up to 1.4e-6 of the largest value (REFINER_TOL 2e-6);
# VelaCFD by 1.2e-7. Must-fail control: the phases' densities formed from
# the mapped p and T after each change (VELA_CVOF_REFINER_RHO=recomputed,
# U 5e-6). The same on 2 processors against the serial reference.
# Must-fail controls: the porosity d 1e5 -> 1.01e5, the damping delta 1e-3 -> 1.1e-3, `bound` compared with the perfectFluid run at the same
# time, the liquid with a constant sigma 0.07 against the liquid reference
# and the moving tank rocking 1% further against the moving reference must
# FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference (REF_CASES="name ..." only those cases).
#
# Usage: tests/multiphase/foundation_compressible_vof_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_compressible_vof_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_compressible_vof_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationCompressibleVoF"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CVOF_TOL:-1e-9}
# The liquid case: OpenFOAM 13 against itself with its pressure tolerance
# changed from 1e-14 to 1e-15 differs by 1.2e-9 in U after this one step.
LIQUID_TOL=${VELA_CVOF_LIQUID_TOL:-5e-9}
MOVING_TOL=${VELA_CVOF_MOVING_TOL:-5e-9}
REFINER_TOL=${VELA_CVOF_REFINER_TOL:-2e-6}
REFINED="$HERE/../solvers/compare_refined.py"
COMPARED="T U p_rgh alpha.water rho"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir water(perfectFluid|liquid) nx ny endTime writeInterval adjust(yes|no)
makeCase() {
    local c=$1 water=$2 nx=$3 ny=$4 endTime=$5 wi=$6 adjust=$7
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 1;
vertices ((0 0 -0.1) (1 0 -0.1) (1 2 -0.1) (0 2 -0.1) (0 0 0.1) (1 0 0.1) (1 2 0.1) (0 2 0.1));
blocks (hex (0 1 2 3 4 5 6 7) ($nx $ny 1) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver compressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $endTime; deltaT 0.0001;
writeControl $([ "$adjust" = yes ] && echo adjustableRunTime || echo timeStep); writeInterval $wi;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep $adjust; maxCo 0.5; maxAlphaCo 0.5; maxDeltaT 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
    div(alphaRhoPhi,T) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 1; nSubCycles 3; MULES { nIter 5; tolerance 1e-2; } }
    ".*(rho|rhoFinal)" { solver diagonal; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; transonic no; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 1; p_rgh 1e5; p 1e5; T 300; }
zones
{
    bubble { type sphere; centre (0.5 0.5 0); radius 0.15; values { alpha.water 0; p_rgh 1e6; p 1e6; T 578; } }
    air { type box; box (-10 1 -1) (10 10 1); values { alpha.water 0; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (water air);"
      if [ "$water" = liquid ]; then
          echo "sigma { type liquidProperties; phase water; }"
      else
          echo "sigma 0.07;"
      fi
    } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.air
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties.air"
    { header dictionary physicalProperties.water
      if [ "$water" = liquid ]; then
          cat <<'EOF'
thermoType { type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy; }
mixture { H2O; }
EOF
      else
          cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState perfectFluid; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0; }
    equationOfState { R 3000; rho0 1027; }
    thermodynamics { Cv 4195; hf 0; }
    transport { mu 3.645e-04; Pr 2.289; }
}
EOF
      fi
    } > "$c/constant/physicalProperties.water"
    local bc='walls { type zeroGradient; } frontAndBack { type empty; }'
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 1; boundaryField { $bc }"
    } > "$c/0/alpha.water"
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField { $bc }"
    } > "$c/0/T"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { walls { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      echo "boundaryField { walls { type calculated; value uniform 1e5; } frontAndBack { type empty; } }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      echo "boundaryField { walls { type fixedFluxPressure; gradient uniform 0; value uniform 1e5; } frontAndBack { type empty; } }"
    } > "$c/0/p_rgh"
}

# makeChannel dir model endTime: a 2-D channel of water with 5% vapour,
# below the saturation pressure, fed through total-pressure inlet and outlet
# (fvModels VoFCavitation with the cavitation model `model`, fvConstraints
# bound on p).
makeChannel() {
    local c=$1 model=$2 endTime=$3
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ((0 0 -0.05) (20 0 -0.05) (20 4 -0.05) (0 4 -0.05) (0 0 0.05) (20 0 0.05) (20 4 0.05) (0 4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (40 8 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((3 7 6 2) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver compressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $endTime; deltaT 1e-08;
writeControl timeStep; writeInterval 5;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no; maxCo 0.5; maxAlphaCo 0.5;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,T) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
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
    "alpha.vapour.*" { nCorrectors 5; nSubCycles 1; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvConstraints
      echo "boundp { type bound; field p; min 200; }"
    } > "$c/system/fvConstraints"
    { header dictionary fvModels
      cat <<EOF
cavitation
{
    type compressible::VoFCavitation;
    model $model;
    KunzCoeffs { liquid water; pSat 2300; UInf 20; tInf 0.005; Cc 1000; Cv 1000; }
    MerkleCoeffs { liquid water; pSat 2300; UInf 20; tInf 0.005; Cc 80; Cv 1e-03; }
    SchnerrSauerCoeffs { liquid water; pSat 2300; n 1.6e+13; dNuc 2.0e-06; Cc 1; Cv 1; }
}
EOF
    } > "$c/constant/fvModels"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (vapour water); sigma 0.07;"
    } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.vapour
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0153; }
    thermodynamics { Cp 2080; hf 0; }
    transport { mu 1.0e-05; Pr 1.0; }
}
EOF
    } > "$c/constant/physicalProperties.vapour"
    { header dictionary physicalProperties.water
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4195; hf 0; }
    transport { mu 3.645e-04; Pr 2.289; }
}
EOF
    } > "$c/constant/physicalProperties.water"
    local fb='frontAndBack { type empty; }'
    { header volScalarField alpha.vapour
      echo "dimensions []; internalField uniform 0.05; boundaryField { inlet { type fixedValue; value uniform 0.05; }"
      echo "outlet { type inletOutlet; inletValue uniform 0.05; value uniform 0.05; } walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.vapour"
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField { inlet { type fixedValue; value uniform 300; }"
      echo "outlet { type inletOutlet; inletValue uniform 300; value uniform 300; } walls { type zeroGradient; } $fb }"
    } > "$c/0/T"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      echo "inlet { type pressureInletOutletVelocity; value uniform (0 0 0); }"
      echo "outlet { type pressureInletOutletVelocity; value uniform (0 0 0); } walls { type noSlip; } $fb }"
    } > "$c/0/U"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 2000; boundaryField {"
      echo "inlet { type calculated; value uniform 2000; } outlet { type calculated; value uniform 2000; }"
      echo "walls { type calculated; value uniform 2000; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 2000; boundaryField {"
      echo "inlet { type prghTotalPressure; p0 uniform 2e5; } outlet { type prghTotalPressure; p0 uniform 1500; }"
      echo "walls { type fixedFluxPressure; } $fb }"
    } > "$c/0/p_rgh"
}

addMotion() {  # dir
    { header dictionary dynamicMeshDict
      cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction oscillatingRotatingMotion;
    origin (0.5 1 0);
    amplitude (0 0 2);
    omega 20;
}
EOF
    } > "$1/constant/dynamicMeshDict"
    sed -i 's/nNonOrthogonalCorrectors 0; }/nNonOrthogonalCorrectors 0; correctPhi no; }/' "$1/system/fvSolution"
    sed -i 's/walls { type noSlip; }/walls { type movingWallVelocity; value uniform (0 0 0); }/' "$1/0/U"
}

addPorosity() {  # dir [d]: a porosityForce fvModel on the upper half (cellZone porous)
    { header dictionary createZonesDict
      echo "porous { type box; zoneType cell; box (-1 0.5 -1) (1 1 1); }"
    } > "$1/system/createZonesDict"
    { header dictionary fvModels
      cat <<EOF2
porosity
{
    type porosityForce;
    porosityForceCoeffs
    {
        cellZone porous;
        type DarcyForchheimer;
        d (${2:-1e5} 2e5 0);
        f (3e1 1e1 0);
        coordinateSystem
        {
            type cartesian;
            origin (0 0 0);
            coordinateRotation { type axesRotation; e1 (0.8 0.6 0); e2 (0 0 1); }
        }
    }
}
EOF2
    } > "$1/constant/fvModels"
}

addDamping() {  # dir: kEpsilon with interface turbulence damping
    { header dictionary momentumTransport
      echo "simulationType RAS; RAS { model kEpsilon; turbulence on; }"
    } > "$1/constant/momentumTransport"
    { header dictionary fvModels
      echo "turbulenceDamping { type compressible::VoFTurbulenceDamping; delta ${2:-1e-3}; }"
    } > "$1/constant/fvModels"
    sed -i 's/^    div(phi,p) Gauss upwind;/&\n    div(rhoPhi,k) Gauss upwind;\n    div(rhoPhi,epsilon) Gauss upwind;/' "$1/system/fvSchemes"
    sed -i 's/^    "T\.\*" {.*/&\n    "(k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }/' \
        "$1/system/fvSolution"
    turbField() {  # dir name value condition dimensions
        { header volScalarField "$2"
          echo "dimensions $5; internalField uniform $3;"
          echo "boundaryField { walls { type $4; value uniform $3; } frontAndBack { type empty; } }"
        } > "$1/0/$2"
    }
    turbField "$1" k 0.01 kqRWallFunction "[0 2 -2 0 0 0 0]"
    turbField "$1" epsilon 0.1 epsilonWallFunction "[0 2 -3 0 0 0 0]"
    turbField "$1" nut 0 nutkWallFunction "[0 2 -1 0 0 0 0]"
    grep -q "div(rhoPhi,epsilon)" "$1/system/fvSchemes"
    grep -q '"(k|epsilon).\*"' "$1/system/fvSolution"
}

addAtmosphere() {  # dir: the top wall becomes an open atmosphere patch
    python3 - "$1" <<'PY'
import re, sys
c = sys.argv[1]
p = c + "/system/blockMeshDict"
s = open(p).read()
s = s.replace("walls { type wall; faces ((3 7 6 2) (0 4 7 3)", "atmosphere { type patch; faces ((3 7 6 2)); }\n    walls { type wall; faces ((0 4 7 3)")
open(p, "w").write(s)
# setFields would write the open patch's updated p_rgh as its value: keep
# 0/p_rgh as written (no value entry; OpenFOAM 13 starts from p0).
# One outer corrector: a second one would recompute the patch density from
# the pressure before the step's last corrector.
p = c + "/system/fvSolution"
s = open(p).read().replace("nOuterCorrectors 3;", "nOuterCorrectors 1;")
open(p, "w").write(s)
p = c + "/system/setFieldsDict"
s = open(p).read().replace(" p_rgh 1e5;", "").replace(" p_rgh 1e6;", "")
open(p, "w").write(s)
bc = {
    "alpha.water": "inletOutlet; inletValue uniform 0; value uniform 0;",
    "T": "inletOutlet; inletValue uniform 300; value uniform 300;",
    "U": "pressureInletOutletVelocity; value uniform (0 0 0);",
    "p": "calculated; value uniform 1e5;",
    "p_rgh": "prghTotalPressure; p0 uniform 1e5;",
    "k": "inletOutlet; inletValue uniform 0.01; value uniform 0.01;",
    "epsilon": "inletOutlet; inletValue uniform 0.1; value uniform 0.1;",
    "nut": "calculated; value uniform 0;",
}
for f, t in bc.items():
    q = c + "/0/" + f
    s = open(q).read()
    s, n = re.subn(r"boundaryField \{", "boundaryField { atmosphere { type " + t + " }", s, count=1)
    assert n == 1, q
    open(q, "w").write(s)
PY
}

addBound() {  # dir
    { header dictionary fvConstraints
      echo "boundp { type bound; field p; min 1e5; }"
    } > "$1/system/fvConstraints"
}

# The cases: name water nx ny endTime writeInterval adjust [bound]
CASES=(
    "perfectFluid perfectFluid 20 40 0.001 5 no"
    "bound perfectFluid 20 40 0.0005 5 no bound"
    "liquid liquid 40 80 0.0001 1 no"
    "adaptive liquid 40 80 0.002 0.001 yes"
    "moving perfectFluid 20 40 0.0002 2 no motion"
    "damping perfectFluid 20 40 0.0005 5 no damping"
    "porosity perfectFluid 20 40 0.0005 5 no porosity"
    "atmosphere perfectFluid 20 40 0.0002 2 no atmosphere"
)
# VoFCavitation cases: name model endTime
CAV_CASES=(
    "cavSchnerrSauer SchnerrSauer 1e-07"
    "cavKunz Kunz 5e-08"
    "cavMerkle Merkle 5e-08"
)
endTimeOf() {
    case $1 in
        perfectFluid) echo 0.001 ;; bound | damping | porosity) echo 0.0005 ;; atmosphere) echo 0.0002 ;; moving) echo 0.0002 ;; liquid) echo 0.0001 ;; adaptive) echo 0.002 ;;
        cavSchnerrSauer) echo 1e-07 ;; cav*) echo 5e-08 ;;
    esac
}
fieldsOf() {
    case $1 in
        cav*) echo "T U p_rgh alpha.vapour rho" ;; damping | atmosphere) echo "$COMPARED k epsilon" ;; *) echo "$COMPARED" ;;
    esac
}

setUp() {  # name -> $WORK/<name>
    local name water nx ny et wi adj b
    for spec in "${CASES[@]}"; do
        read -r name water nx ny et wi adj b <<< "$spec"
        [ "$name" = "$1" ] || continue
        rm -rf "${WORK:?}/$name"
        makeCase "$WORK/$name" "$water" "$nx" "$ny" "$et" "$wi" "$adj"
        [ "$b" = bound ] && addBound "$WORK/$name"
        [ "$b" = motion ] && addMotion "$WORK/$name"
        [ "$b" = damping ] && addDamping "$WORK/$name"
        [ "$b" = porosity ] && addPorosity "$WORK/$name"
        if [ "$b" = atmosphere ]; then addDamping "$WORK/$name"; addAtmosphere "$WORK/$name"; fi
        return 0
    done
    local model
    for spec in "${CAV_CASES[@]}"; do
        read -r name model et <<< "$spec"
        [ "$name" = "$1" ] || continue
        rm -rf "${WORK:?}/$name"
        makeChannel "$WORK/$name" "$model" "$et"
        return 0
    done
    return 1
}

# refinerCase dir: perfectFluid as a 3-D box with the refiner
refinerCase() {
    local c=$1
    rm -rf "$c"
    makeCase "$c" perfectFluid 10 20 0.0026 26 no
    python3 - "$c" <<'PY'
import sys, re
c = sys.argv[1]
p = c + "/system/blockMeshDict"; s = open(p).read()
s = s.replace("-0.1)", "-0.25)").replace("0.1)", "0.25)").replace("(10 20 1)", "(10 20 5)")
s = s.replace("walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0)); }\n    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }",
              "walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }")
assert "frontAndBack" not in s and "(10 20 5)" in s
open(p, "w").write(s)
for f in ("alpha.water", "T", "U", "p", "p_rgh"):
    p = c + "/0/" + f; s = open(p).read()
    s2 = re.sub(r" *frontAndBack \{ type empty; \}", "", s)
    assert s2 != s
    open(p, "w").write(s2)
PY
    { header dictionary dynamicMeshDict
      cat <<'EOF'
topoChanger
{
    type refiner; libs ("libfvMeshTopoChangers.so");
    refineInterval 1; field alpha.water; lowerRefineLevel 0.001; upperRefineLevel 0.999;
    nBufferLayers 1; maxRefinement 2; maxCells 200000; dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
}
REFINER_MESH="points faces owner neighbour boundary"

deltaTs() {  # log -> the deltaT values, one per line
    sed -n 's/^deltaT = //p' "$1"
}

if [ "${MAKE_REFERENCE:-}" = refiner ]; then
    c=$WORK/refiner
    refinerCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed for refiner"; exit 1; }
    rm -rf "${REF:?}/refiner"; mkdir -p "$REF/refiner/polyMesh"
    for f in $COMPARED; do gzip -9 -n -c "$c/0.0026/$f" > "$REF/refiner/$f.gz"; done
    for f in $REFINER_MESH; do gzip -9 -n -c "$c/0.0026/polyMesh/$f" > "$REF/refiner/polyMesh/$f.gz"; done
    grep -E "^(Refined|Unrefined) " "$c/log.foamRun" > "$REF/refiner/changes.txt"
    echo "refiner reference written to $REF/refiner ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    if [ -z "${REF_CASES:-}" ]; then rm -rf "${REF:?}"; fi
    mkdir -p "$REF"
    for name in ${REF_CASES:-perfectFluid bound liquid adaptive cavSchnerrSauer cavKunz cavMerkle moving damping porosity atmosphere}; do
        setUp "$name"
        c=$WORK/$name
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && { [ ! -f system/createZonesDict ] || createZones > log.createZones 2>&1; } &&
            { [ ! -f system/setFieldsDict ] || setFields > log.setFields 2>&1; } &&
            foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $name"; exit 1; }
        et=$(endTimeOf "$name")
        mkdir -p "$REF/$name"
        if [ "$name" = adaptive ]; then
            deltaTs "$c/log.foamRun" > "$REF/$name/deltaT"
        else
            rm -rf "${REF:?}/$name"; mkdir -p "$REF/$name"
            for f in $(fieldsOf "$name"); do gzip -9 -c "$c/$et/$f" > "$REF/$name/$f.gz"; done
        fi
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # name
    local c=$WORK/$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/createZonesDict ] || "$BUILD/vela" createZones > log.createZones 2>&1; } &&
        { [ ! -f system/setFieldsDict ] || "$BUILD/vela" setFields > log.setFields 2>&1; } &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$c/log.vela"; exit 1; }
}

refDir() {  # name -> an unpacked copy of the reference
    local d=$WORK/ref/$1
    rm -rf "$d"; mkdir -p "$d"
    for f in $(fieldsOf "$1"); do gunzip -c "$REF/$1/$f.gz" > "$d/$f"; done
    echo "$d"
}

fail=0
compare() {  # label vela-time-dir ref-name [tol]
    if python3 "$FIELDS" "$2" "$(refDir "$3")" "${4:-$TOL}" $(fieldsOf "$3"); then
        echo "PASS $1"
    else
        echo "FAIL $1"; return 1
    fi
}

for name in perfectFluid bound liquid cavSchnerrSauer cavKunz cavMerkle moving damping porosity atmosphere; do
    setUp "$name"
    runVela "$name"
    tol=$TOL; [ "$name" = liquid ] && tol=$LIQUID_TOL; [ "$name" = moving ] && tol=$MOVING_TOL
    compare "$name" "$WORK/$name/$(endTimeOf "$name")" "$name" "$tol" || fail=1
done

setUp adaptive
runVela adaptive
if diff <(deltaTs "$WORK/adaptive/log.vela") "$REF/adaptive/deltaT" > "$WORK/adaptive/deltaT.diff"; then
    echo "PASS adaptive ($(wc -l < "$REF/adaptive/deltaT") time steps as OpenFOAM 13)"
else
    echo "FAIL adaptive: time steps differ from OpenFOAM 13"; cat "$WORK/adaptive/deltaT.diff"; fail=1
fi

# Must-fail control: the liquid with a constant sigma 0.07 instead of the
# liquid's sigma(T) must not match the reference.
rm -rf "$WORK/liquidSigma"; cp -r "$WORK/liquid" "$WORK/liquidSigma"; rm -rf "$WORK/liquidSigma/0.0001"
sed -i 's/^sigma .*/sigma 0.07;/' "$WORK/liquidSigma/constant/phaseProperties"
(cd "$WORK/liquidSigma" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for liquidSigma"; exit 1; }
if compare "control (liquid, constant sigma)" "$WORK/liquidSigma/0.0001" liquid "$LIQUID_TOL" > "$WORK/liquidSigma/compare.log" 2>&1; then
    cat "$WORK/liquidSigma/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the liquid's surface tension"; fail=1
else
    echo "PASS must-fail control (constant sigma)"
fi

# Must-fail control: the bound must change the solution (VelaCFD's bound
# run against its perfectFluid run at the same time).
mkdir -p "$WORK/control"
if python3 "$FIELDS" "$WORK/bound/0.0005" "$WORK/perfectFluid/0.0005" "$TOL" p_rgh > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the bound constraint"; fail=1
else
    echo "PASS must-fail control (bound vs no bound)"
fi

# Must-fail control: the tank rocking 1% further (amplitude 2 -> 2.02
# degrees) must not match the reference.
rm -rf "$WORK/movingControl"; cp -r "$WORK/moving" "$WORK/movingControl"; rm -rf "$WORK/movingControl/0.0002"
sed -i 's/amplitude (0 0 2);/amplitude (0 0 2.02);/' "$WORK/movingControl/constant/dynamicMeshDict"
(cd "$WORK/movingControl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for movingControl"; exit 1; }
if compare "control (moving, amplitude 2.02)" "$WORK/movingControl/0.0002" moving "$MOVING_TOL" > "$WORK/movingControl/compare.log" 2>&1; then
    cat "$WORK/movingControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the mesh motion"; fail=1
else
    echo "PASS must-fail control (moving, amplitude 2.02)"
fi

# Must-fail control: the Schnerr-Sauer vaporisation coefficient Cv 1 -> 1.01
# must not match the reference.
rm -rf "$WORK/cavControl"; cp -r "$WORK/cavSchnerrSauer" "$WORK/cavControl"; rm -rf "$WORK/cavControl/1e-07" "$WORK/cavControl/5e-08"
sed -i 's/Cc 1; Cv 1; }/Cc 1; Cv 1.01; }/' "$WORK/cavControl/constant/fvModels"
(cd "$WORK/cavControl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for cavControl"; exit 1; }
if compare "control (Cv 1.01)" "$WORK/cavControl/1e-07" cavSchnerrSauer > "$WORK/cavControl/compare.log" 2>&1; then
    cat "$WORK/cavControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the cavitation rate"; fail=1
else
    echo "PASS must-fail control (cavitation Cv)"
fi

# Must-fail control: the porosity d 1e5 -> 1.01e5 must not match.
setUp porosity
rm -rf "$WORK/porosityControl"; mv "$WORK/porosity" "$WORK/porosityControl"
addPorosity "$WORK/porosityControl" 1.01e5
grep -q "d (1.01e5" "$WORK/porosityControl/constant/fvModels"
(cd "$WORK/porosityControl" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
    { [ ! -f system/setFieldsDict ] || "$BUILD/vela" setFields > log.setFields 2>&1; } &&
    "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for porosityControl"; exit 1; }
if compare "control (d 1.01e5)" "$WORK/porosityControl/0.0005" porosity > "$WORK/porosityControl/compare.log" 2>&1; then
    cat "$WORK/porosityControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the porosity"; fail=1
else
    echo "PASS must-fail control (porosity d 1.01e5)"
fi

# Must-fail control: the damping thickness delta 1e-3 -> 1.1e-3 must not
# match the reference.
rm -rf "$WORK/dampingControl"; cp -r "$WORK/damping" "$WORK/dampingControl"; rm -rf "$WORK/dampingControl/0.0"*
sed -i 's/delta 1e-3;/delta 1.1e-3;/' "$WORK/dampingControl/constant/fvModels"
grep -q "delta 1.1e-3;" "$WORK/dampingControl/constant/fvModels"
(cd "$WORK/dampingControl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for dampingControl"; exit 1; }
if compare "control (delta 1.1e-3)" "$WORK/dampingControl/0.0005" damping > "$WORK/dampingControl/compare.log" 2>&1; then
    cat "$WORK/dampingControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the turbulence damping"; fail=1
else
    echo "PASS must-fail control (damping delta 1.1e-3)"
fi

# A phase temperature file: OpenFOAM 13 builds the phase's thermo from
# T.<phase> (its first density), VelaCFD from T. T.water equal to T runs as
# without it; a different T.water is refused.
rm -rf "$WORK/phaseT"; cp -r "$WORK/perfectFluid" "$WORK/phaseT"; rm -rf "$WORK/phaseT/0."*
sed 's/object *T;/object T.water;/' "$WORK/phaseT/0/T" > "$WORK/phaseT/0/T.water"
grep -q "T.water" "$WORK/phaseT/0/T.water"
(cd "$WORK/phaseT" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "FAIL T.water equal to T was refused"; tail -5 "$WORK/phaseT/log.vela"; fail=1; }
if compare "T.water equal to T" "$WORK/phaseT/$(endTimeOf perfectFluid)" perfectFluid > "$WORK/phaseT/compare.log" 2>&1; then
    echo "PASS T.water equal to T"
else
    cat "$WORK/phaseT/compare.log"; fail=1
fi
rm -rf "$WORK/phaseT/0."*
sed -i '0,/^300$/s//301/' "$WORK/phaseT/0/T.water"
grep -qx "301" "$WORK/phaseT/0/T.water"
if (cd "$WORK/phaseT" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "FAIL T.water with one cell at 301 ran instead of being refused"; fail=1
elif grep -q "T.water differs from T" "$WORK/phaseT/log.vela"; then
    echo "PASS T.water different from T: refused"
else
    tail -3 "$WORK/phaseT/log.vela"; echo "FAIL T.water different from T: stopped for another reason"; fail=1
fi

# Refiner (see the header).
r=$WORK/ref/refiner
rm -rf "$r"; mkdir -p "$r/constant" "$r/0.0026/polyMesh"
for f in $COMPARED; do gunzip -c "$REF/refiner/$f.gz" > "$r/0.0026/$f"; done
for f in $REFINER_MESH; do gunzip -c "$REF/refiner/polyMesh/$f.gz" > "$r/0.0026/polyMesh/$f"; done
for v in "" control; do
    d=$WORK/refiner${v:+-$v}
    refinerCase "$d"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "vela failed to prepare $d"; exit 1; }
    if [ -z "$v" ]; then
        (cd "$d" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for refiner"; tail -20 "$d/log.vela"; exit 1; }
        grep -E "^(Refined|Unrefined) " "$d/log.vela" > "$d/changes.txt" || true
        if ! cmp -s "$REF/refiner/changes.txt" "$d/changes.txt"; then
            echo "FAIL refiner: refinement history differs from OpenFOAM 13's"
            diff "$REF/refiner/changes.txt" "$d/changes.txt" | head
            fail=1
        fi
        grep -q Unrefined "$REF/refiner/changes.txt" || { echo "FAIL refiner: the reference has no unrefinement"; fail=1; }
        # shellcheck disable=SC2086
        if python3 "$REFINED" "$r" 0.0026 "$d" 0.0026 "$REFINER_TOL" $COMPARED; then
            echo "PASS refiner ($(wc -l < "$REF/refiner/changes.txt") mesh changes)"
        else
            echo "FAIL refiner"; fail=1
        fi
    else
        (cd "$d" && VELA_CVOF_REFINER_RHO=recomputed "$BUILD/vela" -strict > log.vela 2>&1) ||
            { echo "vela failed for refiner control"; exit 1; }
        # shellcheck disable=SC2086
        if python3 "$REFINED" "$r" 0.0026 "$d" 0.0026 "$REFINER_TOL" $COMPARED > "$d/compare.log" 2>&1; then
            cat "$d/compare.log"; echo "must-fail control PASSED: the comparison cannot see the mapped phase densities"; fail=1
        else
            echo "PASS must-fail control (phase densities formed from p and T after each change)"
        fi
    fi
done

# The refiner on 2 processors (where mpirun is present): each processor's
# fields against the serial reference (the decomposed refiner follows the
# serial run's order). It once read the mapped density past its owned cells.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    d=$WORK/refiner-split
    refinerCase "$d"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "vela failed to prepare $d"; exit 1; }
    { header dictionary decomposeParDict
      echo "numberOfSubdomains 2; method simple; simpleCoeffs { n (1 2 1); }"; } > "$d/system/decomposeParDict"
    (cd "$d" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { echo "vela decomposePar failed"; exit 1; }
    # shellcheck disable=SC2086
    (cd "$d" && $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { echo "FAIL refiner on 2 processors: vela failed"; tail -20 "$d/log.vela"; fail=1; }
    if [ -d "$d/processor1/0.0026" ]; then
        grep -E "^(Refined|Unrefined) " "$d/log.vela" > "$d/changes.txt" || true
        ok=0
        cmp -s "$REF/refiner/changes.txt" "$d/changes.txt" || { echo "  refinement history differs"; ok=1; }
        for q in 0 1; do
            # shellcheck disable=SC2086
            python3 "$REFINED" --part "$d/processor$q" 0.0026 "$r" 0.0026 "$REFINER_TOL" $COMPARED || ok=1
        done
        [ $ok = 0 ] && echo "PASS refiner on 2 processors" || { echo "FAIL refiner on 2 processors"; fail=1; }
    fi
fi

[ $fail = 0 ] && echo "foundationCompressibleVoF: all cases passed" || { echo "foundationCompressibleVoF: FAILED"; exit 1; }
