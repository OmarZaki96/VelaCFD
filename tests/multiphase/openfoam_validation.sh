#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the two-phase VOF solver: VelaCFD (`vela`, interFoam
# cases) against a real OpenFOAM interFoam on the laminar damBreak tutorial
# and variants of it:
#   damBreak             tutorial settings (MULESCorr, 2 alpha correctors,
#                        PISO with 3 correctors), fixed time step
#   damBreakAdjustable   tutorial settings with maxCo/maxAlphaCo time-step
#                        control: the deltaT sequence must be identical
#   damBreakExplicit     explicit MULES with 3 alpha sub-cycles
#   damBreakPimple       momentum predictor, 2 outer correctors, 2 alpha
#                        sub-cycles, alphaApplyPrevCorr
#   damBreakClosed       closed tank (p_rgh needs a reference level)
#   damBreakCN, damBreakCNExplicit
#                        Crank-Nicolson ddt(alpha) (MULESCorr and explicit)
#   damBreakCNFull       Crank-Nicolson for every ddt term (default)
#   damBreakCNMomentum   Crank-Nicolson ddt(rho,U) and ddt(U), Euler alpha
#   damBreakFaceLimited, damBreakFaceLimitedAlpha
#                        faceLimited gradients (default, and grad(alpha.water)
#                        alone with Crank-Nicolson alpha): v1912's alpha flux
#                        limiter takes the default scheme on a blend field
#   damBreakPorosity     explicitPorositySource (DarcyForchheimer, rotated
#                        axes) on a cellZone: fvOptions(rho, U)
#   damBreakSources      vectorSemiImplicitSource on a cellZone and
#                        limitVelocity
#   damBreakLTS          local time stepping (localEuler): rDeltaT from
#                        maxCo/maxAlphaCo, smoothed, spread, swept and damped
#   damBreakAMI          a tank in two blocks joined by a non-conformal
#                        cyclicAMI pair, fixed time step
#   damBreakAMILTS, damBreakCyclicAMILTS
#                        local time stepping across that cyclicAMI pair and
#                        across translational cyclicAMI side walls
#   damBreakRAS          RAS damBreak tutorial (kEpsilon with wall
#                        functions), fixed time step
#   damBreakKOmegaSST    the same with kOmegaSST
#   damBreakRASLTS       RAS damBreak with local time stepping
#   damBreakScalarTransport  RAS damBreak with the angledDuct tutorial's
#                        two-phase scalarTransport function object (own
#                        fvOptions source)
#   damBreakPorousBaffle RAS damBreak with a porousBafflePressure baffle
#   damBreakShaken       moving mesh: the closed tank shaken as a solid body
#                        (oscillatingLinearMotion)
#   sloshingTank2D, testTubeMixer, sloshingTank3D6DoF
#                        v1912 moving-mesh tutorials (solidBody SDA,
#                        multiMotion, tabulated6DoFMotion)
#   damBreakStretched    moving mesh: displacementLaplacian, the open tank's
#                        right wall moves out; damBreakStretchedRAS with
#                        kEpsilon
#   floatingObject       moving mesh: sixDoFRigidBodyMotion floating box
#                        (RAS floatingObject tutorial, Euler ddt)
#   floatingObjectRigidBody  the same with rigidBodyMotion (the tutorial's
#                        default dynamicMeshDict)
#   floatingObjectRigidBodySymmetry  that case with symmetryPlane floor
#                        and side wall
#   floatingObjectCN     floatingObject with the tutorial's CrankNicolson 0.5
#   damBreakStretchedCN  damBreakStretched with CrankNicolson 0.5
#   capillaryRise        capillaryRise tutorial: constantAlphaContactAngle
#                        walls (45 degrees, gradient limit), explicit MULES
#                        with 2 sub-cycles, maxCo/maxAlphaCo 0.2
#   capillaryRiseTimeVarying, capillaryRiseDynamic
#                        timeVaryingAlphaContactAngle and
#                        dynamicAlphaContactAngle walls
#   fallingDrops         extractEulerianParticles on an internal faceZone
#                        and an outlet patch zone (cloud files compared)
# Each case is generated from its tutorial (blockMesh + setFields), the
# linear-solver tolerances are tightened (1e-13, relTol 0) so that the
# comparison checks the discretisation and the algorithm rather than solver
# iteration paths, and alpha.water, U, p_rgh, p and phi are compared (maximum
# difference below 2e-7 of the largest reference value; the codes agree to
# about 4e-8).
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the water viscosity
# changed by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs damBreak twice with binary output and requires
# identical bytes; its control changes the water viscosity by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ] &&
        [ -d "$d/multiphase/interFoam/laminar/capillaryRise" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v interFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream) in
# interFoam; a one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }

fd() { foamDictionary "$@" >/dev/null; }
alphaKey='"alpha.water.*"'
tutorialCase() {  # tutorial dst endTime deltaT adjustTimeStep writeInterval
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/multiphase/interFoam/laminar/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0/alpha.water"
    if [ -f "$c/system/blockMeshDict.m4" ]; then m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"; fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    sed -i '/#sinclude/d' "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry deltaT -set "$4" "$c/system/controlDict"
    fd -entry adjustTimeStep -set "$5" "$c/system/controlDict"
    if [ "$5" = yes ]; then
        fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
    else
        fd -entry writeControl -set runTime "$c/system/controlDict"
    fi
    fd -entry writeInterval -set "$6" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    for k in "$alphaKey" '"pcorr.*"' p_rgh p_rghFinal U '"(U|k|epsilon).*"'; do
        # Only entries the tutorial has (capillaryRise's explicit alpha
        # solution has no linear solver).
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
damBreak() { tutorialCase damBreak/damBreak "$@"; }

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=() extraFields=() aliased=() aliasModes=() refined=() clouds=()

c="$WORK/damBreak"
damBreak "$c" 0.05 0.001 no 0.05
cases+=("damBreak 0.05")

# phaseHydrostaticPressure on the left wall's p_rgh: mixed, the hydrostatic
# value 1e3 + 1000 g.(Cf - (0 0.3 0)) where the face is water (value
# fraction = bounded alpha.water), zero gradient in the air.
c="$WORK/damBreakPhaseHydrostatic"
damBreak "$c" 0.05 0.001 no 0.05
foamDictionary -entry boundaryField/leftWall -set '{ type phaseHydrostaticPressure; phaseFraction alpha.water; rho 1000; pRefValue 1000; pRefPoint (0 0.3 0); value uniform 0; }' "$c/0/p_rgh" > /dev/null
cases+=("damBreakPhaseHydrostatic 0.05")

# Moving meshes (dynamicMotionSolverFvMesh): the tank, closed at the top,
# shaken (oscillatingLinearMotion) or turned (rotatingMotion) as a solid
# body: mesh fluxes, Uf, the moving walls' velocity, correctPhi with the
# stored rAU, MULES with V0/V. (With the open atmosphere, the air moving
# with the tank leaves a relative flux of round-off size on the atmosphere
# faces, whose sign switches totalPressure between inflow and outflow
# differently in the two codes.)
movingDamBreak() {  # name motion-dictionary
    local c=$WORK/$1
    damBreak "$c" 0.05 0.001 no 0.05
    fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
    fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
    fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/alpha.water"
    fd -entry PIMPLE/pRefPoint -add '(0.51 0.51 0.0073)' "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -add 1e5 "$c/system/fvSolution"
    sed -i 's/type *noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh dynamicMotionSolverFvMesh;\nmotionSolverLibs (fvMotionSolvers);\n%s\n' \
        "$2" > "$c/constant/dynamicMeshDict"
    extraFields[$1]="meshPhi Uf"
    cases+=("$1 0.05")
}
movingDamBreak damBreakShaken "motionSolver solidBody; solidBodyMotionFunction oscillatingLinearMotion;
oscillatingLinearMotionCoeffs { amplitude (0.02 0.01 0); omega 40; }"
# Laplacian mesh motion (displacementLaplacian): the open tank (without the
# obstacle, so that the cells stay rectangles) whose right wall moves out:
# the wall's normal velocity, cell volumes that change (V0 in MULES and
# ddt), correctPhi with the stored rAU, and air entering at the top.
# (Where a deforming mesh makes the cells non-orthogonal, the Debian v1912
# build's tensor&vector aliasing (see docs/solvers.md) corrupts
# fvc::reconstruct in every odd cell, and its interFoam then diverges; Vela
# reproduces that with VELA_EMULATE_V1912_ALIASING=1.)
c="$WORK/damBreakStretched"
damBreak "$c" 0.05 0.001 no 0.05
cat > "$c/system/blockMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.146;
vertices ((0 0 -0.05)(4 0 -0.05)(4 4 -0.05)(0 4 -0.05)(0 0 0.05)(4 0 0.05)(4 4 0.05)(0 4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (32 32 1) simpleGrading (1 1 1));
boundary (
 leftWall { type wall; faces ((0 4 7 3)); }
 rightWall { type wall; faces ((2 6 5 1)); }
 lowerWall { type wall; faces ((1 5 4 0)); }
 atmosphere { type patch; faces ((3 7 6 2)); }
 defaultFaces { type empty; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF2
(cd "$c" && rm -rf constant/polyMesh && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
    setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
sed -i 's/type *noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$c/0/U"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh dynamicMotionSolverFvMesh;\nmotionSolverLibs (fvMotionSolvers);\nmotionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }\n' \
    > "$c/constant/dynamicMeshDict"
cat > "$c/0/pointDisplacement" <<'EOF2'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall { type fixedValue; value uniform (0 0 0); }
    rightWall { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.2 0 0))); }
    lowerWall { type slip; }
    atmosphere { type slip; }
    defaultFaces { type empty; }
}
EOF2
fd -entry 'solvers/"cellDisplacement.*"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
extraFields[damBreakStretched]="meshPhi Uf cellDisplacement"
cases+=("damBreakStretched 0.05")

# The same with CrankNicolson 0.5: the mesh flux, the movingWallVelocity
# walls, ddtCorr's mesh-face velocity and the momentum and alpha transport
# all off-centre on the moving mesh.
c="$WORK/damBreakStretchedCN"
rm -rf "$c" && cp -r "$WORK/damBreakStretched" "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
extraFields[damBreakStretchedCN]="meshPhi Uf cellDisplacement"
cases+=("damBreakStretchedCN 0.05")

c="$WORK/damBreakAdjustable"
damBreak "$c" 0.1 0.001 yes 0.05
cases+=("damBreakAdjustable 0.1")

c="$WORK/damBreakExplicit"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 3 "$c/system/fvSolution"
cases+=("damBreakExplicit 0.03")

c="$WORK/damBreakPimple"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 2 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/alphaApplyPrevCorr" -add yes "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("damBreakPimple 0.03")

# Crank-Nicolson off-centring of the alpha equation (ddt(alpha)
# CrankNicolson 0.9; the momentum equation stays Euler), semi-implicit and
# explicit MULES.
c="$WORK/damBreakCN"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/ddt(alpha)' -add 'CrankNicolson 0.9' "$c/system/fvSchemes"
cases+=("damBreakCN 0.05")
c="$WORK/damBreakCNExplicit"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry 'ddtSchemes/ddt(alpha)' -add 'CrankNicolson 0.5' "$c/system/fvSchemes"
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
cases+=("damBreakCNExplicit 0.03")
# Crank-Nicolson everywhere (default CrankNicolson 0.9): alpha, the
# momentum ddt(rho,U), the pressure flux correction ddt(U) and the
# end-of-step alpha flux. And Crank-Nicolson momentum alone.
c="$WORK/damBreakCNFull"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/default' -set 'CrankNicolson 0.9' "$c/system/fvSchemes"
cases+=("damBreakCNFull 0.05")
c="$WORK/damBreakCNMomentum"
damBreak "$c" 0.05 0.001 no 0.05
fd -entry 'ddtSchemes/ddt(rho,U)' -add 'CrankNicolson 0.7' "$c/system/fvSchemes"
fd -entry 'ddtSchemes/ddt(U)' -add 'CrankNicolson 0.7' "$c/system/fvSchemes"
cases+=("damBreakCNMomentum 0.05")

# Limited gradients. v1912's alphaEqn convects the blend
# cnCoeff*alpha1 + (1 - cnCoeff)*alpha1.oldTime() also under Euler: a
# temporary with calculated patches (faceLimited bounds use their values),
# whose limiter gradient is looked up under the expression's name, so it is
# the default scheme, not grad(alpha.water).
c="$WORK/damBreakFaceLimited"
damBreak "$c" 0.02 0.001 no 0.02
fd -entry 'gradSchemes/default' -set 'faceLimited Gauss linear 1' "$c/system/fvSchemes"
cases+=("damBreakFaceLimited 0.02")
c="$WORK/damBreakFaceLimitedAlpha"
damBreak "$c" 0.02 0.001 no 0.02
fd -entry 'gradSchemes/grad(alpha.water)' -add 'faceLimited Gauss linear 1' "$c/system/fvSchemes"
fd -entry 'ddtSchemes/ddt(alpha)' -add 'CrankNicolson 0.9' "$c/system/fvSchemes"
cases+=("damBreakFaceLimitedAlpha 0.02")

# Closed tank: the atmosphere becomes a wall, so p_rgh has no fixed level.
c="$WORK/damBreakClosed"
damBreak "$c" 0.03 0.001 no 0.03
fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/alpha.water"
fd -entry PIMPLE/pRefPoint -add '(0.51 0.51 0.0073)' "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -add 1e5 "$c/system/fvSolution"
cases+=("damBreakClosed 0.03")

# fvOptions(rho, U): a cellZone around the lower part of the water column
# and the interface.
foamHeader() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}
zone() {  # case-dir
    { foamHeader dictionary topoSetDict
      printf 'actions (\n'
      printf ' { name zoneSet; type cellSet; action new; source boxToCell; sourceInfo { box (0 0.03 -1) (0.25 0.2 1); } }\n'
      printf ' { name zone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set zoneSet; } }\n'
      printf ');\n'; } > "$1/system/topoSetDict"
    (cd "$1" && topoSet > log.topoSet 2>&1) || { echo "$1: topoSet failed"; exit 1; }
}
# Porosity (DarcyForchheimer: rho-weighted, with the mixture's rho*nu).
c="$WORK/damBreakPorosity"
damBreak "$c" 0.05 0.001 no 0.05
zone "$c"
{ foamHeader dictionary fvOptions
  printf '%s\n' 'porosity1 { type explicitPorositySource; explicitPorositySourceCoeffs {' \
    '  selectionMode cellZone; cellZone zone; type DarcyForchheimer;' \
    '  DarcyForchheimerCoeffs { d (2e5 5e5 1e5); f (20 50 10);' \
    '    coordinateSystem { type cartesian; origin (0 0 0); coordinateRotation { type axesRotation; e1 (1 1 0); e2 (-1 1 0); } } } } }'
} > "$c/constant/fvOptions"
cases+=("damBreakPorosity 0.05")
# Explicit and implicit momentum sources (unweighted) and a velocity limit.
c="$WORK/damBreakSources"
damBreak "$c" 0.05 0.001 no 0.05
zone "$c"
{ foamHeader dictionary fvOptions
  printf '%s\n' 'src1 { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;' \
    '  injectionRateSuSp { U ((2 0.5 0) -1.5); } }' \
    'limitU { type limitVelocity; selectionMode all; max 0.6; }'
} > "$c/system/fvOptions"
cases+=("damBreakSources 0.05")

# Local time stepping: 30 pseudo-time steps of the tutorial with localEuler.
# A cap of 0.01 s on the local step keeps the comparison out of the range
# where large steps amplify the pressure solution's round-off.
c="$WORK/damBreakLTS"
damBreak "$c" 30 1 no 30
fd -entry writeControl -set timeStep "$c/system/controlDict"
for k in adjustTimeStep maxCo maxAlphaCo; do fd -entry $k -remove "$c/system/controlDict"; done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxAlphaCo -add 0.2 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.01 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTDampingCoeff -add 0.5 "$c/system/fvSolution"
cases+=("damBreakLTS 30")
# cyclicAMI patches. amiTank: a tank without the obstacle in two blocks
# with different cell sizes (20x40 and 17x33 cells) joined by a
# non-conformal cyclicAMI pair; the water column crosses it. damBreakAMI:
# the fixed-step tutorial settings on it (v1912 limits MULES on each AMI
# half with its own cell only and leaves out ddtCorr on AMI faces);
# damBreakAMILTS: damBreakLTS on it (rDeltaT smoothing, spreading and
# sweeping cross the AMI as FaceCellWave's AMI transfer does).
# damBreakCyclicAMILTS: damBreakLTS with the left and right walls made one
# translational cyclicAMI (v1912 moves the sweep origins of the sending
# half in place).
amiTank() {  # case made from a damBreak case
    local c=$1
    rm -rf "${c:?}/constant/polyMesh" "${c:?}"/[1-9]* "${c:?}"/0.[0-9]*
    cat > "$c/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.146;
vertices ( (0 0 0) (2 0 0) (2 4 0) (0 4 0) (0 0 0.1) (2 0 0.1) (2 4 0.1) (0 4 0.1)
           (2 0 0) (4 0 0) (4 4 0) (2 4 0) (2 0 0.1) (4 0 0.1) (4 4 0.1) (2 4 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 40 1) simpleGrading (1 1 1)
         hex (8 9 10 11 12 13 14 15) (17 33 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    leftWall { type wall; faces ((0 4 7 3)); }
    rightWall { type wall; faces ((9 10 14 13)); }
    lowerWall { type wall; faces ((0 1 5 4) (8 12 13 9)); }
    atmosphere { type patch; faces ((3 7 6 2) (11 15 14 10)); }
    amiA { type cyclicAMI; neighbourPatch amiB; transform noOrdering; faces ((1 2 6 5)); }
    amiB { type cyclicAMI; neighbourPatch amiA; transform noOrdering; faces ((8 11 15 12)); }
);
defaultPatch { name defaultFaces; type empty; }
DICT
    for f in U p_rgh alpha.water alpha.water.orig; do
        for a in amiA amiB; do fd -entry "boundaryField/$a" -set "{ type cyclicAMI; }" "$c/0/$f"; done
    done
    fd -entry regions -set '( boxToCell { box (0 0 -1) (0.35 0.2 1); fieldValues ( volScalarFieldValue alpha.water 1 ); } )' "$c/system/setFieldsDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
}
c="$WORK/damBreakAMI"
rm -rf "$c" && cp -r "$WORK/damBreak" "$c"
amiTank "$c"
cases+=("damBreakAMI 0.05")
c="$WORK/damBreakAMILTS"
rm -rf "$c" && cp -r "$WORK/damBreakLTS" "$c"
amiTank "$c"
cases+=("damBreakAMILTS 30")
c="$WORK/damBreakCyclicAMILTS"
rm -rf "$c" && cp -r "$WORK/damBreakLTS" "$c"
for w in leftWall:rightWall:0.584 rightWall:leftWall:-0.584; do
    IFS=: read -r a b d <<<"$w"
    fd -entry "entry0/$a/type" -set cyclicAMI "$c/constant/polyMesh/boundary"
    fd -entry "entry0/$a/inGroups" -remove "$c/constant/polyMesh/boundary" || true
    fd -entry "entry0/$a/neighbourPatch" -add "$b" "$c/constant/polyMesh/boundary"
    fd -entry "entry0/$a/transform" -add translational "$c/constant/polyMesh/boundary"
    fd -entry "entry0/$a/separationVector" -add "($d 0 0)" "$c/constant/polyMesh/boundary"
    for f in U p_rgh alpha.water; do fd -entry "boundaryField/$a" -set "{ type cyclicAMI; }" "$c/0/$f"; done
done
cases+=("damBreakCyclicAMILTS 30")

# Turbulence (the incompressible model on the mixture's nu and phi). With
# maxCo 1 the large steps amplify round-off; a fixed step keeps the
# comparison at ~1e-8.
c="$WORK/damBreakRAS"
tutorialCase ../RAS/damBreak/damBreak "$c" 0.1 0.002 no 0.1
cases+=("damBreakRAS 0.1")
extraFields[damBreakRAS]="k epsilon nut"

# damBreakPorousBaffle: a porousBafflePressure cyclic pair (p_rgh jumps by
# -(D nu + I |Un|/2)|Un| length rho, uniformJump) across the tank, built by
# createBaffles as in the tutorial's Allrun; kEpsilon, fixed step. At 0.3 s
# the water has reached the baffle (jumps of about -700 Pa).
c="$WORK/damBreakPorousBaffle"
tutorialCase ../RAS/damBreakPorousBaffle "$c" 0.3 0.001 no 0.3
(cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { echo "$c: createBaffles failed"; exit 1; }
cases+=("damBreakPorousBaffle 0.3")
extraFields[damBreakPorousBaffle]="k epsilon nut"

# The stretched moving tank with the RAS tutorial's kEpsilon (wall functions
# and the wall distance on the moving mesh).
c="$WORK/damBreakStretchedRAS"
rm -rf "$c" && cp -r "$WORK/damBreakStretched" "$c"
cp "$WORK/damBreakRAS/constant/turbulenceProperties" "$c/constant/"
cp "$WORK/damBreakRAS/system/fvSchemes" "$c/system/"
for f in k epsilon nut; do cp "$WORK/damBreakRAS/0/$f" "$c/0/"; done
fd -entry 'solvers/"(U|k|epsilon).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
fd -entry solvers/U -remove "$c/system/fvSolution"
cases+=("damBreakStretchedRAS 0.05")
extraFields[damBreakStretchedRAS]="k epsilon nut meshPhi Uf"

# The v1912 moving-mesh tutorials: sloshingTank2D (solidBody SDA roll,
# heave and sway) and testTubeMixer (3-D, multiMotion of rotatingMotion
# and oscillatingRotatingMotion), both with 3 alpha sub-cycles and
# correctPhi off. The tilted cells make the Debian v1912 build's
# reconstruct defect matter (see damBreakStretched), so Vela repeats it
# (aliased[]). testTubeMixer's stirred flow amplifies round-off: with one
# write at 0.02 s, OpenFOAM's own U moves by 1.1e-4 when the mesh is scaled
# by 1 + 1e-12. With a write every 0.002 s (which also bounds the time step)
# it moves by at most 3e-8 up to 0.01 s, below the gate's 2e-7,
# while the control moves U by 5.7e-5, so that is what is compared.
dymTutorial() {  # tutorial dst endTime deltaT
    tutorialCase "$1" "$2" "$3" "$4" yes "$3"
    sed -i '/^functions/,$d' "$2/system/controlDict"
    fd -entry writeCompression -set off "$2/system/controlDict"
    for k in '"pcorr.*"' p_rghFinal; do
        foamDictionary -entry "solvers/$k/preconditioner/tolerance" "$2/system/fvSolution" > /dev/null 2>&1 || continue
        fd -entry "solvers/$k/preconditioner/tolerance" -remove "$2/system/fvSolution"
        fd -entry "solvers/$k/preconditioner/relTol" -remove "$2/system/fvSolution"
    done
}
c="$WORK/sloshingTank2D"
dymTutorial sloshingTank2D "$c" 0.5 0.01
cases+=("sloshingTank2D 0.5")
aliased[sloshingTank2D]=1
c="$WORK/testTubeMixer"
dymTutorial testTubeMixer "$c" 0.01 0.0001
fd -entry writeInterval -set 0.002 "$c/system/controlDict"
cases+=("testTubeMixer 0.01")
aliased[testTubeMixer]=1
# sloshingTank3D6DoF: the 3-D tank moved by tabulated6DoFMotion (the
# tutorial's 6DoF.dat table of translations and Euler angles, spline
# interpolated, about CofG).
c="$WORK/sloshingTank3D6DoF"
dymTutorial sloshingTank3D6DoF "$c" 0.05 0.01
cases+=("sloshingTank3D6DoF 0.05")
aliased[sloshingTank3D6DoF]=1
aliasModes[sloshingTank3D6DoF]=3d  # skips the odd and even tries (48 s each)
# The codes agree to ~1e-11 here; water nu x 1.001 moves phi by 5e-9.
tolerance[sloshingTank3D6DoF]=1e-9

# floatingObject (RAS tutorial): a floating box moved by the flow under the
# fluid force on its patch, its weight and moveMeshOuterCorrectors (3 outer
# correctors), with kEpsilon. floatingObject: sixDoFRigidBodyMotion (the
# tutorial's dynamicMeshDict.sixDoF: Newmark, accelerationRelaxation 0.7,
# line and axis constraints); floatingObjectRigidBody: rigidBodyMotion (the
# tutorial's default dynamicMeshDict: Newmark, Py and Ry joints). The
# tutorial's #eval and #codeStream mass and inertia are written out as
# numbers. floatingObject and floatingObjectRigidBody use Euler ddt;
# floatingObjectCN keeps the tutorial's CrankNicolson 0.5 (the mesh flux,
# the movingWallVelocity body patch and ddtCorr's Uf then off-centre too).
# The body state file is compared too. floatingObjectRigidBodySymmetry:
# floatingObjectRigidBody with the floor and the y = 0 wall as symmetryPlane
# patches (symmetryPlane pointDisplacement, as DTCHullMoving's bottom, side
# and midPlane): the floor points keep their height, and the points on the
# edges where the two planes meet move only along x.
floatingObjectCase() {  # name dynamicMeshDict [ddt scheme] [symmetry]
    local c="$WORK/$1"
    rm -rf "$c"
    cp -r "$TUT/multiphase/interFoam/RAS/floatingObject" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    if [ -n "${4:-}" ]; then
        python3 - "$c" <<'PY'
import re, sys
c = sys.argv[1]
p = c + "/system/blockMeshDict"
s = open(p).read()
s = s.replace("            (0 3 2 1)\n            (2 6 5 1)\n            (1 5 4 0)\n", "            (2 6 5 1)\n")
s = s.replace("    atmosphere\n    {", "    floor { type symmetryPlane; faces ( (0 3 2 1) ); }\n"
              "    front { type symmetryPlane; faces ( (1 5 4 0) ); }\n    atmosphere\n    {", 1)
open(p, "w").write(s)
for f in ["U", "alpha.water", "epsilon", "k", "nut", "p_rgh", "pointDisplacement"]:
    p = c + "/0.orig/" + f
    s = open(p).read()
    s = re.sub(r"(boundaryField\s*\{)", r'\1\n    "(floor|front)" { type symmetryPlane; }\n', s, count=1)
    open(p, "w").write(s)
PY
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1 && cp -r 0.orig 0 &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    [ "$2" = dynamicMeshDict ] || cp "$c/constant/$2" "$c/constant/dynamicMeshDict"
    python3 - "$c/constant/dynamicMeshDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"mass\s+#eval\{[^}]*\};", "mass 15;", s)  # 500*0.3*0.2*0.5
s = re.sub(r"momentOfInertia\s+#codeStream.*?#\};\s*\};", "momentOfInertia (0.3625 0.425 0.1625);", s, flags=re.S)
s = re.sub(r"\(\$Lx \$Ly \$Lz\)", "(0.3 0.2 0.5)", s)
s = re.sub(r"^\s*(Lx|Ly|Lz|rhoSolid)\s+[^;]*;\s*$", "", s, flags=re.M)
s = re.sub(r"^\s*rho\s+500;\s*$", "", s, flags=re.M)  # the body density (only in mass's #eval)
open(p, "w").write(s)
PY
    sed -i '/^functions/,$d' "$c/system/controlDict"
    fd -entry endTime -set 0.1 "$c/system/controlDict"
    fd -entry deltaT -set 0.005 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 0.05 "$c/system/controlDict"
    fd -entry writePrecision -set 16 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry ddtSchemes/default -set "${3:-Euler}" "$c/system/fvSchemes"
    fd -entry solvers -set '{
    "alpha.water.*" { nAlphaCorr 3; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
        alphaApplyPrevCorr yes; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 2000; }
    "(U|k|epsilon).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
}' "$c/system/fvSolution"
    # Closed at the top (as damBreakShaken): with the open atmosphere the
    # round-off flux of the moving mesh switches totalPressure and
    # inletOutlet between inflow and outflow differently in the two codes.
    fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
    fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
    for f in alpha.water k epsilon; do fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/$f"; done
    fd -entry boundaryField/atmosphere -set '{ type calculated; value uniform 0; }' "$c/0/nut"
    fd -entry PIMPLE/pRefPoint -add '(0.525 0.475 0.95)' "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -add 0 "$c/system/fvSolution"
    cases+=("$1 0.1")
    aliased[$1]=1
    extraFields[$1]="k epsilon nut meshPhi Uf pointDisplacement"
}
floatingObjectCase floatingObject dynamicMeshDict.sixDoF
floatingObjectCase floatingObjectRigidBody dynamicMeshDict
floatingObjectCase floatingObjectCN dynamicMeshDict.sixDoF "CrankNicolson 0.5"
floatingObjectCase floatingObjectRigidBodySymmetry dynamicMeshDict Euler symmetry

c="$WORK/damBreakKOmegaSST"
tutorialCase ../RAS/damBreak/damBreak "$c" 0.1 0.002 no 0.1
fd -entry RAS/RASModel -set kOmegaSST "$c/constant/turbulenceProperties"
sed 's/epsilonWallFunction/omegaWallFunction/; s/object *epsilon;/object omega;/; s/\[0 2 -3 /[0 0 -1 /' \
    "$c/0/epsilon" > "$c/0/omega"
rm "$c/0/epsilon"
fd -entry 'divSchemes/div(phi,omega)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -remove "$c/system/fvSchemes"
fd -entry wallDist -add '{ method meshWave; }' "$c/system/fvSchemes"
sed -i 's/"(U|k|epsilon)\.\*"/"(U|k|omega).*"/' "$c/system/fvSolution"
cases+=("damBreakKOmegaSST 0.1")
extraFields[damBreakKOmegaSST]="k omega nut"

# Local time stepping with kEpsilon: the turbulence equations take the
# same per-cell time step. The codes agree to ~1e-9 over the first steps;
# round-off then grows (to ~4e-7 after 30 steps), so the gate stops at 15.
c="$WORK/damBreakRASLTS"
tutorialCase ../RAS/damBreak/damBreak "$c" 15 1 no 15
fd -entry writeControl -set timeStep "$c/system/controlDict"
for k in adjustTimeStep maxCo maxAlphaCo; do fd -entry $k -remove "$c/system/controlDict"; done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxAlphaCo -add 0.2 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.005 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTDampingCoeff -add 0.5 "$c/system/fvSolution"
cases+=("damBreakRASLTS 15")
extraFields[damBreakRASLTS]="k epsilon nut"

# damBreakScalarTransport: the RAS damBreak with the angledDuct tutorial's
# scalarTransport function object in its two-phase form (phase
# alpha.water: diffusivity (nu + nut) where alpha > 0.99, v1912 interFoam's
# alphaPhiUn flux, which stays zero, and a unit scalarSemiImplicitSource
# from the object's own fvOptions, times alpha). angledDuct itself blows up
# in the Debian v1912 build (from its first pressure solve, also without
# its porosity zone), so the object runs on damBreak here. The angledDuct
# entries write and enabled are unread in OpenFOAM too and left out.
c="$WORK/damBreakScalarTransport"
tutorialCase ../RAS/damBreak/damBreak "$c" 0.1 0.002 no 0.1
{ foamHeader volScalarField s
  printf '%s\n' 'dimensions [0 0 0 0 0 0 0];' 'internalField uniform 0;' 'boundaryField {' \
    '  "(leftWall|rightWall|lowerWall)" { type zeroGradient; }' \
    '  atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }' \
    '  defaultFaces { type empty; } }'
} > "$c/0/s"
fd -entry functions -add '{ sTransport { type scalarTransport; libs (solverFunctionObjects);
    writeControl outputTime; writeInterval 1; field s; bounded01 false; phase alpha.water;
    fvOptions { unitySource { type scalarSemiImplicitSource;
        scalarSemiImplicitSourceCoeffs { selectionMode all; volumeMode specific; injectionRateSuSp { s (1 0); } } } }
    resetOnStartUp false; } }' "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,s)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry solvers/s -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("damBreakScalarTransport 0.1")
extraFields[damBreakScalarTransport]="k epsilon nut s"

# Contact angle: the tutorial as it is, for about 300 adjustable steps.
c="$WORK/capillaryRise"
tutorialCase capillaryRise "$c" 0.003 1e-5 yes 0.003
cases+=("capillaryRise 0.003")
# Exact on a workstation; on the CI runners the contact-angle line differs
# by 0.7-2.5e-7 of phi (thread reductions), against 1e-2 for the control.
tolerance[capillaryRise]=1e-6
# The same with the angle varying in time (45 to 60 degrees over the run)
# and with the velocity-dependent dynamic angle.
c="$WORK/capillaryRiseTimeVarying"
tutorialCase capillaryRise "$c" 0.003 1e-5 yes 0.003
fd -entry boundaryField/walls -set \
    '{ type timeVaryingAlphaContactAngle; t0 0.0005; thetaT0 45; te 0.0025; thetaTe 60; limit gradient; value uniform 0; }' \
    "$c/0/alpha.water"
cases+=("capillaryRiseTimeVarying 0.003")
# The dynamic angle is decided by round-off where alpha is uniform: there the
# phase-fraction gradient is ~1e-12, its direction is noise, and the angle
# changes by (thetaA - thetaR) tanh(u/uTheta) with the sign of that noise.
# One differing bit grows by about 10x every 10 steps (1e-8 after 25 steps,
# 1e-3 after 140), and which bits agree depends on the time-step sequence
# (the write times adjust it), so the gate stops at 0.0003 (~25 steps).
# The CPU build's parallel sums (the PCG dot products) round differently
# with each OpenMP thread count, which moves those noise-decided angles, so
# this case always runs with 4 threads, whatever the machine.
c="$WORK/capillaryRiseDynamic"
tutorialCase capillaryRise "$c" 0.0003 1e-5 yes 0.0003
fd -entry boundaryField/walls -set \
    '{ type dynamicAlphaContactAngle; theta0 45; uTheta 0.1; thetaA 70; thetaR 20; limit gradient; value uniform 0; }' \
    "$c/0/alpha.water"
cases+=("capillaryRiseDynamic 0.0003")

# Adaptive mesh refinement: the v1912 damBreakWithObstacle tutorial
# (dynamicRefineFvMesh on alpha.water, two levels, one buffer layer, the
# obstacle cut out with topoSet and subsetMesh) on a 16^3 mesh with a fixed
# step, 50 steps that refine and, from t = 0.084, also unrefine (4032 to
# ~21000 cells). The codes number new cells and faces differently, so the
# fields are compared cell by cell matched by position (compare_refined.py);
# rAU and the dumpLevel cellLevel field are written as OpenFOAM does.
c="$WORK/damBreakWithObstacle"
rm -rf "$c" && cp -r "$TUT/multiphase/interFoam/laminar/damBreakWithObstacle" "$c" && chmod -R u+w "$c"
rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0" && rm -f "$c"/0/k "$c"/0/nut "$c"/0/omega
sed -i 's/(32 32 32)/(16 16 16)/' "$c/system/blockMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh -overwrite c0 -patch walls > log.subsetMesh 2>&1 &&
    cp 0/alpha.water.orig 0/alpha.water && setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
rm -rf "$c/constant/polyMesh/sets" "$c/0/alpha.water.orig"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry deltaT -set 0.002 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry writeControl -set runTime "$c/system/controlDict"
fd -entry writeInterval -set 0.1 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry solvers/p_rgh -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }' "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }' "$c/system/fvSolution"
fd -entry 'solvers/"pcorr.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
# p_rgh has a fixed level (the atmosphere): OpenFOAM does not read these either.
fd -entry PIMPLE/pRefPoint -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
cases+=("damBreakWithObstacle 0.1")
refined[damBreakWithObstacle]=1
tolerance[damBreakWithObstacle]=1e-8
extraFields[damBreakWithObstacle]="Uf rAU cellLevel"
# The same with the tutorial's turbulence fields and kOmegaSST (the setup
# of the RAS motorBike tutorial, which refines with turbulence). The wall
# distance (meshWave) depends on the mesh numbering, so the refined meshes
# must be numbered as OpenFOAM numbers them.
cs="$WORK/damBreakWithObstacle_kOmegaSST"
rm -rf "$cs" && cp -r "$c" "$cs"
for f in k omega nut; do cp "$TUT/multiphase/interFoam/laminar/damBreakWithObstacle/0.orig/$f" "$cs/0/$f"; done
fd -entry boundaryField/walls -set '{ type nutkWallFunction; value uniform 5e-07; }' "$cs/0/nut"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n' \
    > "$cs/constant/turbulenceProperties"
fd -entry 'solvers/"(k|omega|B|nuTilda).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; }' \
    "$cs/system/fvSolution"
fd -entry solvers/U/tolerance -set 1e-13 "$cs/system/fvSolution"
cases+=("damBreakWithObstacle_kOmegaSST 0.1")
refined[damBreakWithObstacle_kOmegaSST]=1
tolerance[damBreakWithObstacle_kOmegaSST]=1e-8
# The same without correctPhi: the first alpha solve after each change
# uses the interface normal flux nHatf as mapped (new internal faces
# interpolated like phi), and phi as mapped.
cn="$WORK/damBreakWithObstacle_noCorrectPhi"
rm -rf "$cn" && cp -r "$c" "$cn"
fd -entry PIMPLE/correctPhi -set no "$cn/system/fvSolution"
cases+=("damBreakWithObstacle_noCorrectPhi 0.1")
refined[damBreakWithObstacle_noCorrectPhi]=1
tolerance[damBreakWithObstacle_noCorrectPhi]=1e-8
extraFields[damBreakWithObstacle_noCorrectPhi]="Uf cellLevel"
extraFields[damBreakWithObstacle_kOmegaSST]="Uf rAU cellLevel k omega nut"
# Refinement starting from a snappyHexMesh mesh: the v1912 RAS motorBike
# tutorial (kOmegaSST, up to 4 levels on alpha.water). Its Allrun.pre
# deletes refinementHistory, so the mesh has only cellLevel and pointLevel
# and every cell is a root that cannot be unrefined. The snapped cells are
# distorted (anchor order by signed volume) and the hanging points are not
# on the straight edges. 4 steps of 1e-4 s refine 8655 cells to ~29000;
# the snapped mesh is non-orthogonal, so the Debian build's tensor aliasing
# is on (VELA_EMULATE_V1912_ALIASING=tensor).
cm="$WORK/motorBikeRefine"
rm -rf "$cm" && cp -r "$TUT/multiphase/interFoam/RAS/motorBike" "$cm" && chmod -R u+w "$cm"
mkdir -p "$cm/constant/triSurface" && cp "$TUT/resources/geometry/motorBike.obj.gz" "$cm/constant/triSurface/"
for kv in "endTime 0.0004" "deltaT 1e-4" "adjustTimeStep no" "stopAt endTime" "writeControl timeStep" \
    "writeInterval 4" "writeFormat ascii" "writePrecision 15"; do
    set -- $kv; fd -entry "$1" -set "$2" "$cm/system/controlDict"
done
(cd "$cm" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 && blockMesh > log.blockMesh 2>&1 &&
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 && rm -f constant/polyMesh/refinementHistory &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "$cm: case generation failed"; exit 1; }
# nutkWallFunction reads neither Ks nor Cs (in v1912 too).
sed -i '/^ *[KC]s  *uniform/d' "$cm/0/nut"
for k in p_rgh p_rghFinal '"pcorr.*"'; do
    fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }' "$cm/system/fvSolution"
done
for k in '"U.*"' '"(k|omega|nuTilda).*"'; do
    fd -entry "solvers/$k" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; }' "$cm/system/fvSolution"
done
cases+=("motorBikeRefine 0.0004")
refined[motorBikeRefine]=1
aliased[motorBikeRefine]=1
aliasModes[motorBikeRefine]=tensor
tolerance[motorBikeRefine]=1e-7
extraFields[motorBikeRefine]="cellLevel k omega nut"

# extractEulerianParticles: two water drops and a cube fall through an
# internal faceZone (mid, nLocations 4) and leave through the bottom patch
# (faceZone outlet, nLocations 2). The cloud files, cloudProperties and
# functionObjectProperties are compared (compare_clouds.py); both objects
# write into the same cloud directory, so where the second has no
# particles its empty tag/soi/d/U lists replace the first's (as v1912).
c="$WORK/fallingDrops"
rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
hdr() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"; }
{ hdr dictionary blockMeshDict; cat <<'D'
scale 0.001;
vertices ( (0 0 0) (20 0 0) (20 40 0) (0 40 0) (0 0 20) (20 0 20) (20 40 20) (0 40 20) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 40 20) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7) ); }
    bottom { type patch; faces ( (1 5 4 0) ); }
    top { type patch; faces ( (3 7 6 2) ); }
);
D
} > "$c/system/blockMeshDict"
{ hdr dictionary topoSetDict; cat <<'D'
actions
(
    { name midFaces; type faceSet; action new; source boxToFace; box (-1 0.0199 -1) (1 0.0201 1); }
    { name mid; type faceZoneSet; action new; source setToFaceZone; faceSet midFaces; }
    { name outFaces; type faceSet; action new; source patchToFace; patch bottom; }
    { name outlet; type faceZoneSet; action new; source setToFaceZone; faceSet outFaces; }
);
D
} > "$c/system/topoSetDict"
{ hdr dictionary setFieldsDict; cat <<'D'
defaultFieldValues ( volScalarFieldValue alpha.water 0 volVectorFieldValue U (0 0 0) );
regions
(
    sphereToCell { centre (0.007 0.030 0.008); radius 0.0035; fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0 -1.5 0) ); }
    sphereToCell { centre (0.014 0.034 0.013); radius 0.003; fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0.1 -1.2 0) ); }
    boxToCell { box (0.004 0.024 0.012) (0.008 0.028 0.016); fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0 -1 0.05) ); }
);
D
} > "$c/system/setFieldsDict"
{ hdr dictionary controlDict; cat <<'D'
application interFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 1e-4;
writeControl timeStep; writeInterval 100; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false; adjustTimeStep no; maxCo 0.5; maxAlphaCo 1; maxDeltaT 1;
functions
{
    midParticles { type extractEulerianParticles; libs (fieldFunctionObjects); writeControl writeTime;
        faceZone mid; alpha alpha.water; nLocations 4; }
    outParticles { type extractEulerianParticles; libs (fieldFunctionObjects); writeControl writeTime;
        faceZone outlet; alpha alpha.water; alphaThreshold 0.2; nLocations 2; }
}
D
} > "$c/system/controlDict"
{ hdr dictionary fvSchemes; cat <<'D'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss upwind;
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
D
} > "$c/system/fvSchemes"
{ hdr dictionary fvSolution; cat <<'D'
solvers
{
    alpha.water { nAlphaCorr 1; nAlphaSubCycles 1; cAlpha 1; MULESCorr no; nLimiterIter 3; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
D
} > "$c/system/fvSolution"
{ hdr uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } > "$c/constant/g"
{ hdr dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
{ hdr dictionary transportProperties; cat <<'D'
phases (water air);
water
{
    transportModel Newtonian;
    nu 1e-06;
    rho 1000;
}
air
{
    transportModel Newtonian;
    nu 1.48e-05;
    rho 1;
}
sigma 0.07;
D
} > "$c/constant/transportProperties"
{ hdr volVectorField U; cat <<'D'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    walls { type noSlip; }
    "(bottom|top)" { type pressureInletOutletVelocity; value uniform (0 0 0); }
}
D
} > "$c/0/U"
{ hdr volScalarField alpha.water; cat <<'D'
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    walls { type zeroGradient; }
    "(bottom|top)" { type inletOutlet; inletValue uniform 0; value uniform 0; }
}
D
} > "$c/0/alpha.water"
{ hdr volScalarField p_rgh; cat <<'D'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    walls { type fixedFluxPressure; value uniform 0; }
    "(bottom|top)" { type totalPressure; p0 uniform 0; value uniform 0; }
}
D
} > "$c/0/p_rgh"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "fallingDrops: case generation failed"; exit 1; }
cases+=("fallingDrops 0.03")
clouds[fallingDrops]="0.01 0.02 0.03"  # compared to 1e-9 (they agree to ~1e-12)

# --- run and compare -----------------------------------------------------------
fields="alpha.water U p_rgh p phi"
fail=0
vela() {  # case-dir log-file
    if [[ $1 == */capillaryRiseDynamic_vela* ]]; then
        OMP_NUM_THREADS=4 "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    else
        "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    fi
}
cmpFields() {  # vela-time-dir reference-time-dir tolerance fields... (case: $name)
    if [ -n "${refined[$name]:-}" ]; then
        local a=$1 b=$2 tol=$3
        shift 3
        python3 "$HERE/../solvers/compare_refined.py" "${a%/*}" "${a##*/}" "${b%/*}" "${b##*/}" "$tol" "$@"
    else
        python3 "$COMPARE" "$@"
    fi
}
# The Debian v1912 build's reconstruct defect hits every odd or every even
# cell, depending on the build's memory alignment: an aliased case runs
# with VELA_EMULATE_V1912_ALIASING=odd and, if that does not match, even,
# then 3d (the pattern seen on three-dimensional deforming meshes).
aliasMode=""
for entry in "${cases[@]}"; do
    read -r name t <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control" "${v}_pristine"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    cp -r "$c" "${v}_pristine"
    (cd "$c" && of interFoam > log.interFoam 2>&1) || { echo "$name: interFoam failed"; tail "$c/log.interFoam"; exit 1; }
    tol=${tolerance[$name]:-2e-7}
    unset VELA_EMULATE_V1912_ALIASING
    if [ -n "${aliased[$name]:-}" ]; then
        for aliasMode in ${aliasModes[$name]:-odd even 3d}; do
            rm -rf "$v" && cp -r "${v}_pristine" "$v"
            VELA_EMULATE_V1912_ALIASING=$aliasMode vela "$v" "$v/log.vela" || break
            cmpFields "$v/$t" "$c/$t" "$tol" $fields ${extraFields[$name]:-} > /dev/null && break
        done
        export VELA_EMULATE_V1912_ALIASING=$aliasMode
        echo "== $name: VELA_EMULATE_V1912_ALIASING=$aliasMode"
    else
        vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    fi
    grep -q "^VelaCFD .* vela (interFoam)" "$v/log.vela" || { echo "$name: vela did not run interFoam"; fail=1; }
    echo "== $name (t = $t)"
    cmpFields "$v/$t" "$c/$t" "$tol" $fields ${extraFields[$name]:-} || fail=1
    if [ -f "$c/$t/uniform/sixDoFRigidBodyMotionState" ] || [ -f "$c/$t/uniform/rigidBodyMotionState" ]; then
        python3 "$HERE/../solvers/compare_body_state.py" "$v/$t" "$c/$t" "$tol" || fail=1
    fi
    for tc in ${clouds[$name]:-}; do
        echo "  clouds at $tc:"
        python3 "$HERE/../functionObjects/compare_clouds.py" "$v/$tc" "$c/$tc" 1e-9 || fail=1
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.interFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water viscosity x 1.001.
    python3 "$HERE/perturb_phase.py" "${v}_control" water nu 1.001 > /dev/null
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if cmpFields "${v}_control/$t" "$c/$t" "$tol" $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu.water x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    if [ -n "${clouds[$name]:-}" ]; then
        tc=${clouds[$name]##* }
        if python3 "$HERE/../functionObjects/compare_clouds.py" "${v}_control/$tc" "$c/$tc" 1e-9 > "${v}_control/clouds.txt"; then
            echo "  must-fail control (clouds): PASSED the comparison, so the gate cannot see nu.water x 1.001"
            cat "${v}_control/clouds.txt"; fail=1
        else
            echo "  must-fail control (clouds): detected (as required)"
        fi
    fi
    unset VELA_EMULATE_V1912_ALIASING
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the water viscosity gives different bytes.
d="$WORK/damBreak_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/damBreak" "$d$k"
    rm -rf "$d$k"/0.* "$d$k"/[1-9]* "$d$k"/log.interFoam
    fd -entry endTime -set 0.02 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.02 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_phase.py" "${d}ulp" water nu ulp > /dev/null
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreak, 20 steps, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cat "${d}1/0.02"/{alpha.water,U,p_rgh,p,phi}) <(cat "${d}2/0.02"/{alpha.water,U,p_rgh,p,phi}); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cat "${d}1/0.02"/{alpha.water,U,p_rgh,p,phi}) <(cat "${d}ulp/0.02"/{alpha.water,U,p_rgh,p,phi}); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all interFoam validation gates passed"
