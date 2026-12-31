# Two-phase flow: interFoam cases

`vela` runs a case whose `system/controlDict` names `application interFoam;`
with the two-phase volume-of-fluid solver (`velaInter`, `src/solvers/inter.cpp`).
It covers two incompressible, isothermal, immiscible fluids on a static mesh,
as OpenFOAM's `interFoam` (v1912) does. The behaviour below was derived from
the published equations and from comparing results with OpenFOAM, not from
its source.

## What is solved

- **Phase fraction** `alpha.<phase1>`, transported with the volumetric flux
  plus the interface-compression flux `cAlpha |phi/|Sf|| nHatf`, with the
  `div(phi,alpha)` scheme for the transport term and `div(phirb,alpha)` for
  the compression term. Compression is switched off on boundary faces.
- **MULES** keeps alpha in [0, 1]:
  - `MULESCorr no`: explicit MULES (limited high-order flux).
  - `MULESCorr yes`: semi-implicit. An implicit upwind predictor (solved with
    the `alpha.<phase1>` linear solver), then `nAlphaCorr` limited
    corrections. Corrections after the first are under-relaxed by 0.5.
  - `nLimiterIter`, `nAlphaSubCycles` (sub-cycling), `alphaApplyPrevCorr`,
    `icAlpha` (isotropic compression), and `scAlpha` (shear compression)
    are read.
- **Mixture properties**: `rho = alpha1 rho1 + alpha2 rho2`. The viscosity
  is the alpha-weighted mixture of the phases' dynamic viscosities, using
  alpha limited to [0, 1].
- **Surface tension**: continuum surface force `sigma K grad(alpha)`, with
  curvature `K = -div(nHatf)` and the face normal from `grad(alpha)` plus
  `deltaN = 1e-8 / cbrt(mean cell volume)`. `sigma` is read as a value or as
  `{ type constant; sigma ...; }`.
- **Gravity** through `p_rgh = p - rho g.h`. `gh` and `ghf` are measured from
  `hRef` (`constant/hRef`, optional). Surface tension and gravity both enter
  the face fluxes (`phig`), so a still, flat interface stays still.
- **Pressure-velocity coupling**: PISO/PIMPLE on `p_rgh`
  (`momentumPredictor`, `nOuterCorrectors`, `nCorrectors`,
  `nNonOrthogonalCorrectors`). Velocity is rebuilt with `fvc::reconstruct` of
  the corrected face fluxes. The `ddtCorr` flux correction is scaled with
  `rho rAU`. `p` is updated from `p_rgh`, and a closed domain is anchored with
  `pRefCell`/`pRefPoint` and `pRefValue`.
- **Turbulence**: any incompressible model of the single-phase solvers
  (RAS kEpsilon, kOmegaSST, ..., LES), solved as in interFoam with the
  volumetric flux and the mixture's kinematic viscosity. The momentum
  equation uses `rho*nuEff = rho (nut + nu)`, and the model is corrected
  after the pressure correctors (`turbOnFinalIterOnly`).
- **CorrectPhi** at start-up makes the initial flux divergence free.
- **Time step control**: `adjustTimeStep` with both `maxCo` and `maxAlphaCo`.
  The alpha Courant number is taken over cells near the interface
  (0.01 <= alpha <= 0.99).
- **Contact angle**: `constantAlphaContactAngle` walls (`theta0` in
  degrees, `limit none | gradient | zeroGradient | alpha`). Each interface
  correction turns the boundary normal so that it meets the wall at `theta0`
  (Brackbill et al.'s wall adhesion), and the phase-fraction gradient on the
  wall follows from that normal. The correction runs after each alpha
  sub-cycle and once more after the alpha solution, as in interFoam.
  `timeVaryingAlphaContactAngle` ramps the angle linearly from `thetaT0`
  at `t0` to `thetaTe` at `te` (inside alpha sub-cycles it uses the
  sub-cycle's time, as interFoam does). `dynamicAlphaContactAngle` uses
  `theta0 + (thetaA - thetaR) tanh(u/uTheta)`, with `u` the velocity of the
  wall cell along the wall, resolved along the interface normal projected
  onto the wall.
- **Crank-Nicolson alpha** (`ddt(alpha) CrankNicolson <psi>`): from the
  second step, the alpha transport uses the off-centred flux
  `phiCN = cnCoeff phi + (1 - cnCoeff) phi.oldTime()` and the high-order
  flux the off-centred phase fraction, with `cnCoeff = 1/(1 + psi)`, as in
  interFoam. Alpha sub-cycling is refused with it (as in OpenFOAM).
- **Crank-Nicolson momentum** (`ddt(rho,U) CrankNicolson <psi>`, and
  `ddt(U)` for the pressure equation's flux correction): the momentum
  equation keeps the stored derivative of rho U, the flux correction the
  off-centred history of U and phi (both as in the single-phase solvers).
  With Crank-Nicolson alpha as well, the alpha flux is turned into its
  end-of-step value, `(alphaPhi - (1 - cnCoeff) alphaPhi.oldTime())/cnCoeff`,
  and the mass flux uses `phi` rather than `phiCN`, as interFoam does.
- **Local time stepping** (`ddtSchemes { default localEuler; }`): each
  pseudo-time step sets a per-cell 1/deltaT from the flow Courant number
  (`maxCo`, default 0.9) and, near the interface, from the interface
  Courant number (`maxAlphaCo`, default 0.2), bounded by `maxDeltaT`. The
  result is smoothed (`rDeltaTSmoothingCoeff`, 0.1), spread across the
  interface (`nAlphaSpreadIter`, `alphaSpreadDiff`, `alphaSpreadMin/Max`),
  swept (`nAlphaSweepIter`, 5), and damped (`rDeltaTDampingCoeff`), as in
  interFoam. All keywords go in the PIMPLE dictionary. The smoothing waves
  run on the host in OpenFOAM's visiting order, because their 1% tolerance
  makes the result depend on that order. Turbulence equations use the
  same per-cell time step. With cyclic patches and in decomposed runs the
  waves cross the coupled faces as OpenFOAM's FaceCellWave does (coupled
  faces where alpha jumps start the spread and the sweep; each cyclic half
  and processor patch passes its changed faces across before the first
  sweep and after each cell-to-face sweep, the sweep's origins relative to
  the face they cross). The sweep ties between equidistant faces, so a
  decomposed run differs from the serial one wherever the visiting order
  changes the winner, in OpenFOAM too (8e-3 in alpha after 30 steps of the
  4-processor damBreak); VelaCFD matches OpenFOAM's decomposed run
  (`tests/parallel/parallel_validation.sh`: damBreakLTS on 2 and 4 ranks,
  damBreakCyclicLTS with processorCyclic faces, ~1e-8).
  Across cyclicAMI patches the waves follow v1912's FaceCellWave: an AMI
  face is not a coupled face, so it starts unchanged and only passes on
  what its cell gives it; each face then takes the information of every
  face it overlaps on the other half (changed or not), in AMI order; for a
  translational or rotational AMI the sweep origins of the sending half
  are moved relative to its face centres in place, as v1912 does.
  cyclicACMI and cyclicPeriodicAMI patches work the same way (an
  uncovered ACMI face receives nothing), and a cyclicAMI pair split between
  processors gathers the other half's faces from every processor.
- **cyclicAMI patches** (as v1912): MULES limits each AMI half with its
  own cell's factor only (the halves are not synchronised), and the
  flux-correction term (ddtCorr) is left out on AMI faces.
- **Boundary conditions** used by the tutorials: `fixedFluxPressure`,
  `totalPressure` (in Pa, using `rho`), `pressureInletOutletVelocity`,
  `inletOutlet`, `noSlip`, `zeroGradient`, `empty`, and every other condition
  the single-phase solvers support.
- **fvOptions** (`constant/fvOptions` or `system/fvOptions`) on the momentum
  equation, as `fvOptions(rho, U)` in interFoam: each option uses the same
  density-weighted form as in the compressible solvers (porosity with the
  mixture's `rho` and `rho*nu`), constraints act on the momentum matrix,
  and corrections (such as `limitVelocity`) run after each velocity update.
- **Decomposed runs** (`mpirun -np N vela -parallel`): MULES, the
  interface curvature and contact-angle walls work across processor
  boundaries; checked against OpenFOAM's decomposed `interFoam` in
  `tests/parallel/parallel_validation.sh` (damBreak, RAS damBreak and
  capillaryRise on 3 and 4 processes, ~2e-8 from OpenFOAM and ~1e-11 from
  VelaCFD's serial run).
- **Moving meshes** (`constant/dynamicMeshDict` with
  `dynamicMotionSolverFvMesh`: `solidBody`, the Laplacian solvers and
  `sixDoFRigidBodyMotion` and `rigidBodyMotion` with `rho rho;`, see solvers.md), as interFoam
  does it: the mesh moves at the
  first outer corrector (every one with `moveMeshOuterCorrectors`), `gh` and
  `ghf` follow the cell and face centres, and with `correctPhi` (on by
  default) the flux is rebuilt from `Uf` and corrected with the stored
  `rAU` (1 before the first pressure corrector), then made relative to the
  mesh motion. MULES and the alpha and momentum time derivatives use the
  old cell volumes, the flux correction uses the old face velocity `Uf`
  through the current faces, and `movingWallVelocity` walls carry the mesh
  flux. Alpha sub-cycling works on a moving mesh (each sub-cycle with the
  step's old and new cell volumes, as interFoam). Euler and
  `CrankNicolson <psi>` time stepping (local time stepping is refused on a
  moving mesh). With Crank-Nicolson, as v1912: the derivatives keep the
  volume-weighted history (`V0`, `V00`; `V00` starts as a copy of `V0` when
  the scheme is first used), the flux correction uses the face velocity's
  derivative `ddtCorrDdt0(Uf)` instead of the flux's, and the mesh flux seen
  by `movingWallVelocity` and by `makeRelative` is the scheme's off-centred
  one (`meshPhiCN_0`), advanced at every use: once per moving-wall patch at
  each evaluation of U's boundary conditions, and once per `makeRelative`
  or `makeAbsolute`. The tutorial floatingObject with `CrankNicolson 0.5`
  matches v1912 to about 5e-9 (`floatingObjectCN`).
- **Adaptive refinement** (`dynamicRefineFvMesh`, see
  [solvers.md](solvers.md#adaptive-mesh-refinement)): after each mesh change
  the flux is rebuilt from the mapped `Uf`, corrected with the mapped `rAU`
  and the mixture is updated. Validated against OpenFOAM v1912 on
  damBreakWithObstacle (16^3, 50 steps with refinement and unrefinement,
  2e-10).
- **Rotating frames** (`constant/MRFProperties`), see
  [MRF zones in the interFoam family](#mrf-zones-in-the-interfoam-family).
- **Output**: `alpha.<phase1>`, `U`, `p_rgh`, `p`, `phi` and
  `alphaPhi0.<phase1>` are written in OpenFOAM's layout, so OpenFOAM can
  restart from them.

## Refused (with an error, or with -strict)

- `temperatureDependentAlphaContactAngle` and waves. Adaptive refinement
  (`dynamicRefineFvMesh`) works in `interFoam` only; see
  [Adaptive mesh refinement](solvers.md#adaptive-mesh-refinement).
- Mesh motion with local time stepping or a ddt scheme other than Euler, and mesh motion in compressibleInterFoam,
  multiphaseInterFoam and interPhaseChangeFoam.
- `backward`, and local time stepping together with a decomposed run or
  coupled patches.
- Non-Newtonian phase transport models.
- Function objects that need the two-phase stress or density: `forces`,
  `forceCoeffs`, `wallShearStress`, `yPlus`, `scalarTransport`, `pressure`.

## Validation

`tests/multiphase/openfoam_validation.sh <build-dir>` runs OpenFOAM v1912
`interFoam` and `vela -strict` on the laminar damBreak tutorial, four
variants of it, and the capillaryRise tutorial:

| case | settings | t | max rel. difference |
|---|---|---|---|
| damBreak | tutorial (MULESCorr, 2 alpha correctors, PISO 3) | 0.05 | ~2e-8 |
| damBreakAdjustable | maxCo/maxAlphaCo time step; identical deltaT sequence | 0.1 | ~1e-8 |
| damBreakExplicit | explicit MULES, 3 sub-cycles | 0.03 | ~1e-12 |
| damBreakPimple | momentum predictor, 2 outer correctors, 2 sub-cycles, alphaApplyPrevCorr | 0.03 | ~4e-8 |
| damBreakCN | ddt(alpha) CrankNicolson 0.9 (MULESCorr) | 0.05 | ~8e-8 |
| damBreakCNExplicit | ddt(alpha) CrankNicolson 0.5, explicit MULES | 0.03 | ~4e-12 |
| damBreakCNFull | default CrankNicolson 0.9 (alpha, momentum, flux correction) | 0.05 | ~1.2e-7 |
| damBreakCNMomentum | ddt(rho,U) and ddt(U) CrankNicolson 0.7, Euler alpha | 0.05 | ~4e-8 |
| damBreakClosed | closed tank, pRefPoint/pRefValue | 0.03 | ~2.5e-8 |
| damBreakPorosity | explicitPorositySource (DarcyForchheimer, rotated axes) on a cellZone | 0.05 | ~3e-8 |
| damBreakSources | vectorSemiImplicitSource on a cellZone, limitVelocity | 0.05 | ~4e-8 |
| damBreakLTS | localEuler, maxCo 0.5, maxAlphaCo 0.2, maxDeltaT 0.01, damping 0.5, 30 steps | 30 | ~5e-8 |
| damBreakAMI | the tank in two blocks (20x40 and 17x33 cells) joined by a non-conformal cyclicAMI pair, water column across it, fixed time step 0.001 | 0.05 | ~1e-10 |
| damBreakAMILTS | damBreakLTS on that mesh | 30 | ~1e-9 |
| damBreakCyclicAMILTS | damBreakLTS with the side walls made one translational cyclicAMI | 30 | ~5e-8 |
| damBreakRAS | RAS tutorial (kEpsilon, wall functions), fixed time step 0.002 | 0.1 | ~1e-8 |
| damBreakKOmegaSST | the same with kOmegaSST | 0.1 | ~2e-8 |
| damBreakPorousBaffle | RAS tutorial with its porousBafflePressure baffle (createBaffles), fixed time step 0.001; water reaches the baffle (jumps of about -700 Pa) | 0.3 | ~3e-8 |
| damBreakPhaseHydrostatic | laminar damBreak with a `phaseHydrostaticPressure` p_rgh on the left wall (rho 1000, pRefValue 1000, pRefPoint (0 0.3 0)) | 0.05 | ~2e-8 |
| damBreakRASLTS | RAS tutorial with localEuler (k and epsilon on the local time step), 15 steps | 15 | ~4e-9 |
| damBreakShaken | closed tank (noSlip lid, pRefPoint) shaken by oscillatingLinearMotion; meshPhi and Uf compared too | 0.05 | ~2e-8 |
| damBreakStretched | displacementLaplacian: open tank without the obstacle, right wall moving out at 0.2 m/s | 0.05 | ~1.4e-8 |
| damBreakStretchedRAS | the same with the RAS tutorial's kEpsilon | 0.05 | ~1e-8 |
| damBreakStretchedCN | damBreakStretched with `CrankNicolson 0.5` (movingWallVelocity walls) | 0.05 | ~1.2e-8 |
| sloshingTank2D | tutorial: solidBody SDA, 3 alpha sub-cycles, correctPhi off (with the v1912 reconstruct defect emulated) | 0.5 | ~1e-11 |
| sloshingTank3D6DoF | tutorial: solidBody tabulated6DoFMotion from its 6DoF.dat (v1912 reconstruct defect emulated, `=3d`) | 0.2 | ~1e-11 |
| floatingObject | RAS tutorial (kEpsilon): a box floating under `sixDoFRigidBodyMotion` (Newmark, line and axis constraints, 3 outer correctors with `moveMeshOuterCorrectors`), Euler ddt, closed at the top (with the open atmosphere the moving mesh's round-off flux switches `totalPressure` between inflow and outflow differently in the two codes); v1912 reconstruct defect emulated (`=3d`) | 0.1 | ~5e-9 (body state ~1e-11) |
| floatingObjectCN | floatingObject with the tutorial's own `CrankNicolson 0.5` (mesh flux, body patch, ddtCorr, momentum, alpha and kEpsilon off-centred on the moving mesh) | 0.1 | ~5e-9 (body state ~1e-11) |
| floatingObjectRigidBody | the same with the tutorial's default `rigidBodyMotion` (a cuboid on Py and Ry joints, Newmark, 3 outer correctors with `moveMeshOuterCorrectors`) | 0.1 | ~5e-9 (joint state ~1e-11) |
| floatingObjectRigidBodySymmetry | floatingObjectRigidBody with the floor and the y = 0 wall as `symmetryPlane` patches (symmetryPlane pointDisplacement, as DTCHullMoving) | 0.1 | ~6e-9 (joint state ~1e-11) |
| testTubeMixer | tutorial (3-D): multiMotion of rotatingMotion and oscillatingRotatingMotion; the stirred flow amplifies round-off, so 43 steps | 0.02 | ~3e-10 |
| sloshingTank3D6DoF | tutorial (3-D): solidBody tabulated6DoFMotion from the tutorial's 6DoF.dat; reconstruct defect emulated (`=3d`); 5 steps | 0.05 | ~1e-11 |
| damBreakScalarTransport | RAS damBreak with the angledDuct tutorial's two-phase `scalarTransport` function object (`phase alpha.water`, unit source from its own `fvOptions`; angledDuct itself blows up in the Debian v1912 build); `s` compared too | 0.1 | ~2e-8 (s ~1e-10) |
| capillaryRise | contact angle 45 degrees with gradient limit, explicit MULES, 2 sub-cycles, adjustable time step (275 steps) | 0.003 | ~2e-12 |
| capillaryRiseTimeVarying | timeVaryingAlphaContactAngle, 45 to 60 degrees from t = 0.0005 to 0.0025 | 0.003 | ~2e-12 |
| capillaryRiseDynamic | dynamicAlphaContactAngle (theta0 45, thetaA 70, thetaR 20, uTheta 0.1), ~140 steps | 0.0009 | ~4e-12 |

The comparison covers `alpha.water`, `U`, `p_rgh`, `p` and `phi`, plus
the turbulence fields in the RAS cases. Linear
solvers run at a tolerance of 1e-13 with relTol 0, and the threshold is 2e-7
of the largest reference value. Must-fail controls change the water
viscosity by 0.1%, which gives differences of 3e-6 to 8e-6, and each one
must fail the comparison. A determinism gate runs damBreak twice with binary
output and requires identical bytes. Changing the water viscosity by one ULP
must give different bytes.

`tests/solvers/test_inter.cpp` covers `fvc::reconstruct`, a still water layer
(velocity stays at round-off and `p` is hydrostatic), and a collapsing column
in a closed tank (phase volume is conserved and alpha stays bounded, with the
same determinism checks).

On Ubuntu's v1912 package, `interFoam` aborts in `dictionary::digest()`. The
script builds a one-function `LD_PRELOAD` shim to work around this.

The moving-mesh gates keep the cells rectangles on purpose. Where a
deforming mesh turns the cells, the Debian v1912 build's
`tmp<symmTensorField> & tmp<vectorField>` defect (see
[solvers.md](solvers.md)) corrupts `fvc::reconstruct` in every odd cell,
so its `U` is wrong there, and on the damBreak mesh with a sliding lid its
interFoam diverges within ten steps. `VELA_EMULATE_V1912_ALIASING=odd` (or `1`)
repeats the defect in Vela's `fvc::reconstruct` (validation only): with it,
a 4x4 sheared box matches v1912 to 2e-15 and the sliding-lid damBreak
diverges the same way. Vela's exact reconstruct stays stable on it.
Whether the defect hits the odd or the even cells depends on the build's
memory alignment (`=even` for the sloshingTank2D tutorial), so the tutorial
gates try both and print the one that matches. On the three-dimensional
floatingObject mesh the build shows a third pattern, `=3d`: y uses the
updated x in odd cells, z uses the updated x in odd cells and the updated x
and y in even cells (found by trying each combination; it brings U from
4e-4 to 1e-8).

## MRF zones in the interFoam family

`constant/MRFProperties` zones (OpenFOAM's MRF: `cellZone`, `origin`,
`axis`, `omega`, `nonRotatingPatches`) act in interFoam, interIsoFoam,
interMixingFoam, multiphaseInterFoam, driftFluxFoam and compressibleInterFoam,
the members of the family whose v1912 solvers apply them:

- the Coriolis force `rho Omega x U` in the zone's cells (`MRF.DDt(rho, U)`);
- wall faces of the zone that are not in `nonRotatingPatches` move with the
  frame (`MRF.correctBoundaryVelocity`), except in compressibleInterFoam,
  whose v1912 momentum equation leaves them as they are;
- the predicted flux is made relative to the frames (zone faces), the
  `ddtCorr` flux correction is zeroed on the zone's faces, and
  `fixedFluxPressure` gradients use the relative wall flux.

interPhaseChangeFoam, interCondensatingEvaporatingFoam, twoLiquidMixingFoam,
cavitatingFoam, icoReactingMultiphaseInterFoam and
compressibleMultiphaseInterFoam never read `MRFProperties` in v1912, so a
case with MRF zones is refused there.

`tests/multiphase/inter_mrf_openfoam_validation.sh <build-dir>` runs OpenFOAM
v1912 and `vela -strict` on each solver's tutorial physics on a 32x32 box
whose lower-left quarter is an MRF zone (4 rad/s about its centre; the
bottom wall rotates with it, the others are `nonRotatingPatches`; the free
surface crosses the zone boundary), fixed time steps and linear solvers at
round-off:

| case | physics | end | agreement |
|---|---|---|---|
| interFoamBox | interFoam mixerVessel2D | 0.2 s (200 steps) | ~2e-14 |
| interIsoBox | the same with isoAdvector | 0.2 s | ~4e-15 |
| multiphaseInterBox | multiphaseInterFoam mixerVessel2D, four layers, closed (pRefCell) | 0.1 s | ~4e-12 |
| driftFluxBox | driftFluxFoam RAS mixerVessel2D (kEpsilon) | 0.1 s | ~4e-11 |
| interMixingBox | interMixingFoam damBreak, no surface tension | 0.1 s | ~3e-10 |
| compressibleInterBox | compressibleInterFoam depthCharge2D | 0.05 s (500 steps) | ~7e-10 |
| mixerVessel2D | the interFoam tutorial itself | 2 steps of 1e-4 s | ~1e-13 |

The tolerance is 1e-9 (1e-8 for compressibleInterBox, where OpenFOAM's own
response to one ULP of the initial pressure is 6e-10 of U after 500 steps).
The v1912 mixerVessel2D tutorials (interFoam, multiphaseInterFoam,
driftFluxFoam) do not run in the Debian v1912 build: its `fvc::reconstruct`
defect (see [multiphaseEulerFoam cases](#multiphaseeulerfoam-cases)) gives
velocities of 1e4 m/s in the first step on the curved mesh, and OpenFOAM
stops with a floating-point exception a few steps later. The mixerVessel2D
case runs VelaCFD with `VELA_EMULATE_V1912_ALIASING=1` for the two steps
OpenFOAM completes; on the Cartesian boxes the product is exact. Each
comparison has a must-fail control (omega +0.1%), and a determinism gate
runs interFoamBox twice (identical bytes; one ULP of omega must change
them).

## compressibleInterFoam cases

A case whose `system/controlDict` names `application compressibleInterFoam;`
runs two compressible, non-isothermal, immiscible fluids
(`src/solvers/compressible_inter.cpp`), as OpenFOAM's `compressibleInterFoam`
(v1912) does on a static mesh. The interface handling above (MULES,
sub-cycles, compression, surface tension, contact angles, gravity) is the
same. On top of it:

- **Thermo per phase.** `constant/thermophysicalProperties` names the
  `phases`, `pMin` and `sigma`; each phase has its own
  `constant/thermophysicalProperties.<phase>` (`heRhoThermo`, `pureMixture`,
  `const` or `sutherland` transport, `hConst` or `eConst`, either energy
  form) evaluated at the shared temperature `T`. Equations of state:
  `perfectGas`, `rhoConst`, `incompressiblePerfectGas`, `perfectFluid`
  (`rho = rho0 + p/(R T)`) and `rPolynomial`
  (`1/rho = C0 + C1 T + C2 T^2 - C3 p - C4 p T`). `T.<phase>` are written
  as OpenFOAM does.
- **Phase fraction** with the compressibility sources of the last pressure
  corrector's dilatation `dgdt` (implicit where it removes the phase,
  explicit where it adds it, plus `alpha div(phi)`), in the explicit and the
  semi-implicit MULES paths.
- **Momentum** on the mixture density `rho = alpha1 rho1 + alpha2 rho2`,
  with the continuity error `ddt(rho) + div(rhoPhi)` removed implicitly;
  the laminar stress uses `mu = alpha1 mu1 + alpha2 mu2`.
- **Temperature**, with the pressure work `div(phi,p)` (its own scheme), the
  kinetic energy terms and the phase-weighted `1/Cv`, then the phases'
  thermo at the new temperature.
- **p_rgh**, with each phase's compressibility switched on where its
  volume fraction is positive (`pos(alpha)`, 0 where alpha is exactly 0); afterwards `p` is limited
  to `pMin`, the phase densities follow the pressure change, and `p_rgh` is
  recomputed from `p`.

The old-time values follow OpenFOAM's, including where it first stores them
during the first time step (the mixture density after the phase fraction,
the kinetic energy at the temperature equation, the phase densities at the
pressure equation), and `alpha2`'s, which with alpha sub-cycles OpenFOAM
stores again at each pressure equation, so `ddt(alpha2)` sees the current
value.

Turbulence (RAS and LES, as OpenFOAM's `compressibleInterPhaseTransportModel`
in its mixture form) is one compressible model on the mixture: its equations
use the mixture density, `rhoPhi` (so `div(rhoPhi,k)` and the like select
their schemes) and `nu = mu/rho` with the current density. The turbulent
thermal diffusivity `alphat = rho nut/Prt` (`Prt` from the model
coefficients, default 1; `compressible::alphatWallFunction` walls with their
own `Prt`) adds to each phase's diffusivity in the temperature equation.
The case needs `0/alphat`.

`simulationType twoPhaseTransport` (OpenFOAM's
`compressibleInterPhaseTransportModel` with a model per phase, as in the
climbingRod tutorial) reads `constant/turbulenceProperties.<phase>` for each
phase. Each phase is laminar `Stokes` or `Maxwell` (viscoelastic, `nuM` and
`lambda`, stress field `0/sigma.<phase>`). The phase models work on the
phase's fraction, its thermo density and its mass flux
`alphaRhoPhi.<phase>`, set right after the alpha solve:
`interpolate(rho1) alphaPhi10` for the first phase and
`interpolate(rho2) (phi - alphaPhi10)` for the second. The momentum
equation takes the sum of the phases' stresses. The Maxwell stress equation
`ddt(alpha rho sigma) + div(alphaRhoPhi, sigma) + alpha rho sigma/lambda =
alpha rho (twoSymm(sigma & grad(U)) - nuM/lambda twoSymm(grad(U)))` is
solved after the pressure correctors on the final outer corrector
(`sigma.<phase>` / `sigma.<phase>Final` solver settings). The only fvOption
allowed with it is `(scalar|vector|symmTensor)PhaseLimitStabilization` on a
Maxwell stress (`-Sp(max(residualAlpha - alpha, 0) rho rate, sigma)`, with
`rate` the `rLambda.<phase>` field). The explicit divergence terms of the
phase stresses must be `Gauss linear`; the stress convection scheme
`div(alphaRhoPhi.<phase>,sigma.<phase>)` can be any supported one.
Turbulent phase models (RAS/LES per phase) are refused.

Adaptive refinement in compressibleInterDyMFoam (`dynamicRefineFvMesh`)
works for OpenFOAM v2412 cases (and in OpenFOAM 13/14 compressibleVoF with
the refiner). The mesh only refines and never moves, but v2412 still treats
it as changing: after each refinement or unrefinement it sets the flux from
the mapped `Uf`, corrects it with CorrectPhi (`correctPhi` defaults to on)
and updates the mixture before the first predictor. `K` is mapped like any
registered field, so a merged cell takes the mean of its children's `K`.
`tests/multiphase/compressible_refine_v2412_validation.sh` checks one
refining and one coarsening step on depthCharge2D (20x40) against stored
v2412 results (1e-10). v1912 cases with `dynamicRefineFvMesh` in
compressibleInterFoam are still refused.

Refused: `transonic yes`, fvOptions (other than the stabilisation above),
local time stepping, and any ddt scheme other than Euler.

MULES on wedge patches: OpenFOAM v1912's limiter sets lambda to 0 on wedge
faces through a sliced field whose assignment does nothing, so wedge faces
keep lambda 1 and are never limited. VelaCFD does the same. It matters only
when there is flux through the wedge faces (swirl, as climbingRod's
rotating rod).

`tests/multiphase/two_phase_transport_openfoam_validation.sh <build-dir>`
runs climbingRod (80x80 wedge cells, rotating rod, Maxwell liquid with the
stabilisation, 0.05 s with adjustable time steps), the same with 2 outer
correctors, and with both phases Stokes. Phase fraction, pressure, density
and the Maxwell stress agree to about 1e-11 and the time-step sequences are
identical. U agrees to about 1e-5 of its largest value: at the start the
flux through the atmosphere patch is round-off with different signs in the
two codes, which switches a few top faces of `pressureInletOutletVelocity`
to inflow in one code only.

`tests/multiphase/compressible_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `compressibleInterFoam` and `vela -strict` on the depthCharge
tutorials on coarse meshes, with linear solvers at 1e-13 (p_rgh with
DIC-PCG):

| case | settings | steps | after the first step | at the end |
|---|---|---|---|---|
| depthCharge2D | tutorial (explicit MULES, 2 sub-cycles, PISO 2), 20x40 | 20 | ~2e-10 | ~1.4e-7 |
| depthCharge2DMULESCorr | semi-implicit MULES, 2 alpha correctors, no sub-cycles | 10 | ~2e-10 | ~4e-8 |
| depthCharge2DPimple | momentum predictor, 2 outer correctors | 10 | ~1.4e-10 | ~7e-10 |
| depthCharge2DAdjustable | maxCo/maxAlphaCo 0.25; identical deltaT sequence | 10 | | ~5e-11 |
| depthCharge2DOpen | open top: fixedValue `p_rgh`, inletOutlet alpha and T | 10 | ~2e-10 | ~1e-9 |
| depthCharge3D | tutorial (water `rPolynomial`), 12x24x12 | 5 | ~3e-10 | ~5e-10 |

The first time step is held to 1e-8, later steps to 2e-5. The gap is
OpenFOAM's `pos(alpha)` (0 where alpha is exactly 0): MULES leaves alpha
values of order +-1e-20 near the interface, and in a cell they can take
opposite signs in the two codes, which switches a phase's compressibility
term on in one and off in the other. The local difference this makes (up
to ~3e-6 of the largest value in depthCharge2D's steps 3 and 4) does not
grow. Must-fail controls change the water compressibility by
0.1% (perfectFluid `R`, rPolynomial `C3`), which gives differences of about
3e-4, and each must fail. A determinism gate runs depthCharge2D twice with
binary output and requires identical bytes, and a one-ULP change of the water
`R` must change them. `tests/solvers/test_compressible_inter.cpp` checks the
liquid equations of state and a small depth charge (bounded alpha, mass to
5e-4, the same determinism checks).

### compressibleInterFilmFoam

`application compressibleInterFilmFoam;` runs the same solver with a surface
film region (`constant/surfaceFilmProperties`, see
[lagrangian.md](lagrangian.md) for the film itself), as OpenFOAM v1912's
`compressibleInterFilmFoam`:

- The film evolves once per time step before the PIMPLE loop, sampling
  the mixture `U`, `p`, `rho` and `T` next to the wall. It must be a
  `thermoSingleLayer` film whose liquid (`filmThermoModel liquid`) is
  listed under `liquids` in `constant/thermophysicalProperties.<phase1>`
  (OpenFOAM's SLGThermo of the first phase).
- Transfer model `VoFPatchTransfer` (`deltaFactorToVoF`,
  `deltaFactorToFilm`, `alphaToVoF`, `alphaToFilm`, `transferRateCoeff`):
  film mass goes to the VOF liquid where the film is thicker than
  `2 deltaFactorToVoF/deltaCoeffs` of the wall cell or the wall cell is
  more than `alphaToVoF` liquid, and liquid comes back into a thin film
  (`delta < 2 deltaFactorToFilm/deltaCoeffs`) under a little liquid
  (`0 < alpha < alphaToFilm`), `transferRateCoeff` of the mass per step,
  with the film's `hs` or the liquid's energy. As in v1912 both branches
  can fire in one cell, and the masses logged and kept in the
  OutputProperties (`transferredMass`, `patchTransferredMasses`) take the
  last one.
- The gas side: the film's mass source `Srho` (per cell next to the wall)
  is taken off the continuity error where positive, enters the first
  phase's pressure equation as `- Srho/rho1`, and the temperature equation
  as `pos(Srho) (Sh/Cp1 + 298.15 Srho)`; that equation has no
  `contErr/rho p` term (v1912's film variant). The liquid's own volume
  fraction gets no source (v1912 has none either).
- Not supported: film phase change (the gas phase has no vapour specie),
  `VoFPatchTransfer patches`, the `VoFSolidificationMeltingSource` option,
  `transonic` PIMPLE.

Validated by `tests/film/inter_film_validation.sh` (gate `interFilm`): a
2-D box with a water column, a pool and a film on one wall, transfer in
both directions, 20 steps and a restart; fields, film fields and the
transferred masses agree with v1912 to about 1e-10.

## interPhaseChangeFoam cases

A case whose `system/controlDict` names `application interPhaseChangeFoam;`
runs a liquid and its vapour, both incompressible and isothermal, with mass
transfer between them (`src/solvers/inter_phase_change.cpp`), as OpenFOAM's
`interPhaseChangeFoam` (v1912) does on a static mesh. The interface handling
of interFoam cases applies, with these differences:

- **Cavitation models.** `constant/transportProperties` names
  `phaseChangeTwoPhaseMixture` (`Kunz`, `Merkle` or `SchnerrSauer`), `pSat`
  and the model's `<model>Coeffs` (`UInf`, `tInf`, `Cc`, `Cv`; or `n`,
  `dNuc`, `Cc`, `Cv`). The models give condensation and vaporisation rates
  from the static pressure `p` against `pSat` and the phase fraction.
- **Phase fraction** with the rates as sources: implicit for
  vaporisation minus condensation, explicit for condensation, plus
  `alpha div(phi)`. The rates are evaluated once per alpha equation, from
  `p` and alpha as they stand at its start. In the semi-implicit path,
  `alpha.vapour` keeps its start-of-equation value through the upwind
  predictor and is first updated after the first MULES correction, as in
  OpenFOAM (the compression flux of the first correction uses it).
- **p_rgh** with the pressure-dependent rates as an implicit term and an
  explicit term in `pSat - rho g.h`, evaluated once per pressure corrector.
- **Momentum** with the continuity error `ddt(rho) + div(rhoPhi)` removed
  implicitly.
- **Viscosity frozen at its initial value.** In v1912 the three models
  override the mixture's `correct()` with an empty function, so the mixture
  viscosity is never updated from the phase fraction after start-up. VelaCFD
  reproduces this; the interface curvature is updated after the alpha
  equation as usual.
- **Time step** from `maxCo` alone (`maxAlphaCo` and the interface Courant
  number are not used by `interPhaseChangeFoam`).
- The compression flux `phic` is kept on boundary faces (interFoam zeroes
  it there), and there is no previous-corrector compression flux
  (`alphaApplyPrevCorr`) or shear compression (`scAlpha`).

Turbulence works as in interFoam cases (the validation runs kOmegaSST with
wall functions). Refused: fvOptions, local time stepping and any ddt scheme
other than Euler.

**interPhaseChangeDyMFoam.** A case naming `application
interPhaseChangeDyMFoam;` runs the same model on a moving mesh
(`constant/dynamicMeshDict`, as in interFoam cases; topology changes are
refused). As in v1912 there is no start-up flux correction; `rAU` is always
created (1 until the first pressure corrector) and `Uf` is kept. The
divergence of the absolute flux is taken at the start of each step, before
the motion, and the correction after the motion (`correctPhi`, on by
default) solves `laplacian(rAUf, pcorr) == div(phi) - divU`, so it needs a
`pcorr` solver. `moveMeshOuterCorrectors` moves the mesh in every outer
corrector. The validation's `inflowMoving` case translates the inflow tank
as a solid body (oscillatingLinearMotion); it agrees to about 1e-11 (p to
1e-8, the level of the static cases). The v1912 propeller tutorial needs
snappyHexMesh and is not run.

`tests/multiphase/phase_change_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `interPhaseChangeFoam` and `vela -strict` on generated cases.
The v1912 tutorial (cavitatingBullet) needs snappyHexMesh and diverges in
OpenFOAM itself (the time step collapses, then a floating-point exception)
on any mesh coarse enough for CI. The cases are therefore a 2D water tank,
0.1 x 0.2 m with 16 x 32 cells, whose open top is held at 1500 Pa, below
`pSat` = 2300 Pa: the water boils near the top and the vapour condenses
lower down. They use the tutorial's fluid properties, model coefficients and
schemes, with linear solvers at 1e-13 (p_rgh with DIC-PCG):

| case | settings | steps | after the first step | at the end (alpha) |
|---|---|---|---|---|
| tankSchnerrSauer | closed bottom, semi-implicit MULES, 2 correctors | 100 | ~6e-8 | ~9e-9 (6e-13) |
| tankKunz | the same, Kunz | 100 | ~6e-9 | ~4e-10 (5e-13) |
| tankMerkle | the same, Merkle (strong vaporisation) | 100 | ~8e-7 | ~1.5e-6 (1e-11) |
| tankExplicit | explicit MULES, 2 alpha sub-cycles | 100 | ~9e-8 | ~2e-9 (3e-13) |
| tankPimple | momentum predictor, 2 outer correctors | 50 | ~7e-8 | ~3e-9 (2e-13) |
| inflow | 0.5 m/s through the bottom, slip walls, `icAlpha 0.5` | 100 | ~6e-9 | ~1.2e-8 (4e-13) |
| inflowExplicit | the same, explicit MULES | 100 | ~6e-9 | ~1.1e-8 (6e-13) |
| inflowRAS | inflow with kOmegaSST and wall functions (k, omega, nut compared too) | 20 | ~5e-7 | ~5e-7 (4e-11) |
| inflowAdjustable | `maxCo 0.1`; identical deltaT sequence | 52 | | ~2e-10 (2e-10) |

The numbers are the largest difference of alpha.water, p_rgh, p, U and phi
relative to their largest values. The phase fraction agrees to 1e-11 or
better; the rest is the level of the converged pressure solves (the tanks
start at rest, so the first step's `phi` is only ~1e-9). The first step is
held to 2e-6, later steps to 2e-5. Must-fail controls raise `pSat` by 0.1%,
and each must fail. A determinism gate runs tankSchnerrSauer twice with
binary output and requires identical bytes, and a one-ULP change of `pSat`
must change them. `tests/solvers/test_inter_phase_change.cpp` checks the
three models' rates against their formulas and a small boiling tank (vapour
at the top, liquid at the bottom, bounded alpha, the same determinism
checks).

## interCondensatingEvaporatingFoam cases

A case whose `system/controlDict` names
`application interCondensatingEvaporatingFoam;` runs a liquid and its vapour,
both incompressible, with condensation and evaporation driven by the
temperature (`src/solvers/inter_condensating_evaporating.cpp`), as OpenFOAM's
`interCondensatingEvaporatingFoam` (v1912) does on a static mesh. The alpha,
momentum and time-step handling are those of interPhaseChangeFoam cases
(above), with these differences:

- **Properties.** Each phase dictionary in `constant/transportProperties`
  also gives `kappa`, `Cp`, `Cv` and `hf` (formation enthalpy; the latent
  heat is `hf.vapour - hf.liquid`), and the top level gives the turbulent
  Prandtl number `Prt`. `constant/thermophysicalProperties` gives `TSat`.
  `constant/phaseChangeProperties` selects `phaseChangeTwoPhaseModel
  constant` (the only v1912 model) with `constantCoeffs { coeffC; coeffE; }`:
  condensation `coeffC rho_v alpha_v max(TSat - T, 0)` and evaporation
  `coeffE rho_l alpha_l max(T - TSat, 0)`, from the temperature at the start
  of the time step (the phase fractions limited to [0, 1]).
- **Temperature** `T` in rho Cp form: `ddt(rhoCp, T) + div(rhoCpPhi, T) -
  Sp(ddt(rhoCp) + div(rhoCpPhi), T) - laplacian(kappaEff, T)` with the latent
  heat of the transferred mass as a source, solved once per outer corrector
  after the momentum equation. `rhoCpPhi = interpolate(cp) rhoPhi`, so its
  divergence scheme is `div((interpolate(cp)*rhoPhi),T)`; `kappaEff = kappa
  + rho cp nut/Prt`; cp and kappa are mixed with the limited phase fraction.
- **Density** solved from `ddt(rho) + div(rhoPhi) = 0` after the alpha
  equation (so the momentum continuity error is round-off), and reset to
  `alpha1 rho1 + alpha2 rho2` at the end of the time step. A `rho` file in
  the start time is read if present.
- **p_rgh** with the volume source `(1/rho_l - 1/rho_v)(mDot_c - mDot_v)`.
  A case whose p_rgh has no fixed level anywhere (a closed vessel) is
  refused: the phases are incompressible, so the pressure equation has no
  solution once mass changes phase.
- **Interface normal and curvature frozen at their initial values.** v1912
  never calls `interface.correct()` in this solver, so the compression flux
  direction and the surface tension curvature keep their start-up values.
  The mixture viscosity is frozen as in interPhaseChangeFoam cases. VelaCFD
  reproduces both.
- **interfaceHeatResistance** (v2412 cases only; refused under v1912):
  `phaseChangeTwoPhaseModel interfaceHeatResistance;` with `R` and `spread`
  (in `interfaceHeatResistanceCoeffs` or at the top level). Before each
  outer iteration's phase fraction (and once at start-up) the interface area
  per volume is the isoface area of the cells cut by the 0.5 isosurface of
  the point-interpolated alpha, and the rates are `interfaceArea R max(TSat
  - T, 0)/L` (condensation) and `interfaceArea R max(T - TSat, 0)/L`
  (evaporation), `L = |hf.vapour - hf.liquid|`. The alpha sources divide them
  by `rho_l (alpha + SMALL)`, the latent heat is `Sp(interfaceArea R, T) -
  interfaceArea R TSat`, and the p_rgh source uses the rates spread by
  `fvc::spreadSource` (a solve of `s - laplacian(D, s) = mDot` named
  `mDotSmear`, `D = spread/sqr(gAverage(nonOrthDeltaCoeffs))`, rescaled into
  the pure phases) once a rate exceeds 1e-3. `interfaceArea`, `mDotc` and
  `mDote` are written. Serial runs only. Gate `heatResistanceV2412`
  (`tests/multiphase/heat_resistance_v2412_validation.sh`).
- `p` is written as `p_rgh + rho g.h` from the first pressure corrector on;
  the `p` file of the start time is not used (it would only set a reference
  level).

Turbulence works as in interFoam cases (the validation runs the tutorial's
kOmegaSST with wall functions). Refused: fvOptions, local time stepping and
any ddt scheme other than Euler.

`tests/multiphase/condensating_evaporating_openfoam_validation.sh
<build-dir>` runs OpenFOAM v1912 `interCondensatingEvaporatingFoam` and
`vela -strict` on the condensatingVessel tutorial (FC-72 vapour at TSat =
366 K in a 2 x 10 mm vessel, cold left wall at 360 K, open top, 60 x 50
cells), with linear solvers at 1e-14. The tutorial starts at TSat, so its
first step has no phase change and a top-patch flux of ~1e-22 whose sign
decides the top `inletOutlet` conditions of k and omega (round-off decides
the result there); the gates therefore start the vapour at 365.5 K, so it
condenses from the first step. The tutorial's `symGaussSeidel` for T also
stops at `maxIter` far from convergence once the eddy diffusivity is large,
so the gates solve T with DILU-PBiCGStab.

| case | settings | steps | largest difference (alpha) |
|---|---|---|---|
| vesselRAS | the tutorial (kOmegaSST, 2 alpha sub-cycles), vapour at 365.5 K, deltaT 1e-5 | 20 | ~1e-9 (2e-11) |
| vesselLaminar | the same, laminar | 20 | ~1e-9 (2e-11) |
| pool | a liquid pool in the bottom 30% at 366.01 K, left wall at 367 K (evaporation); laminar, `cAlpha 1`, surface tension, momentum predictor, 2 outer correctors | 20 | ~1e-9 (1e-11) |
| poolAdjustable | the pool with kOmegaSST and `maxCo 0.25`; identical deltaT sequence | 14 | ~4e-8 (9e-11) |

The numbers are the largest difference of alpha.liquid, T, p_rgh, p, rho,
U, phi (and k, omega, nut) relative to their largest values. The first step
is held to 1e-7, later steps to 1e-6. Must-fail controls raise `TSat` by
0.01%, and each must fail. A determinism gate runs vesselRAS twice with
binary output and requires identical bytes, and a one-ULP change of `TSat`
must change them. `tests/solvers/test_inter_condensating_evaporating.cpp`
checks the model's rates against their formulas and a small condensing
vessel (liquid forms, bounded alpha and T, the same determinism checks).

## multiphaseInterFoam cases

A case whose `system/controlDict` names `application multiphaseInterFoam;`
runs any number of incompressible, isothermal, immiscible fluids
(`src/solvers/multiphase_inter.cpp`), as OpenFOAM's `multiphaseInterFoam`
(v1912) does on a static mesh:

- **Phases.** `constant/transportProperties` lists the `phases` as
  `( <name> { transportModel Newtonian; nu ...; rho ...; } ... )` and the
  surface tension of every pair as `sigmas ( (<phase> <phase>) <value> ... )`.
  Each phase has its own `alpha.<phase>`; `alphas` (the sum of the phase
  index times its fraction, for viewing) is written with them.
- **Phase fractions** by explicit MULES only (the `alpha` solver dictionary
  needs `nAlphaSubCycles` and `cAlpha`). For each phase the flux is the
  scheme's flux plus a compression flux against every other phase, with the
  pairwise interface normal. Each correction is limited on its own, the
  corrections are then scaled to sum to zero on every face, and after the
  update the fractions are rescaled by `1 + (1 - sum)` against drift.
- **Mixture** density and viscosity are fraction-weighted
  (`nu = sum alpha rho nu / sum alpha rho`), updated after the phase
  fractions in every outer corrector.
- **Surface tension** is the sum over pairs of
  `sigma_ij K_ij (alpha_j snGrad(alpha_i) - alpha_i snGrad(alpha_j))`, each
  pair with its own curvature. Momentum and `p_rgh` are interFoam's.
- **Time step** from `maxCo` and `maxAlphaCo`, the interface Courant number
  counting cells where any phase lies between 0.01 and 0.99.
- **Contact angles.** `alphaContactAngle` walls list
  `thetaProperties ( (<phase> <phase>) theta0 uTheta thetaA thetaR ... )`.
  For each pair whose first phase (in the `phases` order) has the condition,
  the wall normal used for that pair's curvature is turned to the angle
  (dynamic when `uTheta > 0`; written for the other order the angles are
  `180 - theta`). The phase fraction itself has zero gradient there. As in
  OpenFOAM, the condition on the last phase has no effect (damBreak4phase
  sets it on `alpha.air` only).

Turbulence (RAS and LES) is the incompressible model of interFoam, on the
mixture viscosity.

A closed domain (no boundary fixes `p_rgh`) is anchored with `pRefCell` or
`pRefPoint` and `pRefValue`, as in interFoam. MRF zones work as in interFoam
(see [MRF zones in the interFoam family](#mrf-zones-in-the-interfoam-family)).

**Moving meshes.** v1912's `multiphaseInterFoam` runs on a `dynamicFvMesh`
(there is no separate multiphaseInterDyMFoam; the name in the
mixerVesselAMI2D tutorial's `controlDict` is accepted as an alias). Mesh
motion works as in interFoam cases: the mesh moves at the start of the
first outer corrector (every one with `moveMeshOuterCorrectors`), followed
by the flux correction with `pcorr` when `correctPhi` is on (the default).
Adaptive refinement is refused. The `multiphaseInterMovingBox` case of
`tests/multiphase/inter_mrf_openfoam_validation.sh` (the four-layer box
translating as a solid body, movingWallVelocity walls) agrees to about
1e-11 at 0.05 s. The mixerVesselAMI2D tutorial does not run in v1912 itself:
its `"(U|alpha)"` solver entry hides `"alpha.*"`, so `nAlphaSubCycles` is
not found; VelaCFD stops the same way.

**Crank-Nicolson.** `ddt(U)`/`ddt(rho,U)` may be `CrankNicolson`, on
static and moving meshes. v1912 never reads `ddt(alpha)` here (the phase
fractions are explicit MULES), so only the momentum equation and `ddtCorr`
follow the scheme; on a moving mesh the mesh flux and moving-wall velocities
are off-centred as in pimpleFoam (see [numerics](numerics.md)).

Refused: fvOptions, local time stepping, ddt schemes other than Euler and
CrankNicolson, and alpha sub-cycles together with more than one outer corrector.

`tests/multiphase/multiphase_openfoam_validation.sh <build-dir>` runs OpenFOAM
v1912 `multiphaseInterFoam` and `vela -strict` on the damBreak4phase
tutorial (water, oil, mercury and air; 2268 cells), with linear solvers at
1e-13 (p_rgh and pcorr with DIC-PCG), writing every step:

| case | settings | steps | largest difference |
|---|---|---|---|
| damBreak4phase | tutorial (4 alpha sub-cycles, PISO 2) | 20 | ~6e-11 |
| damBreak4phaseAdjustable | maxCo/maxAlphaCo 0.5 to t = 0.2; identical deltaT sequence | 112 | ~2e-10 |
| damBreak4phaseOuter | no sub-cycles, cAlpha 0.5, momentum predictor, 2 outer correctors | 20 | ~2e-10 |
| damBreak4phaseSigmas | a different sigma for each pair | 20 | ~6e-11 |
| damBreak4phaseInlet | oil flowing in through the left wall (fixedValue fractions) | 50 | ~9e-11 |
| damBreak4phaseContactAngle | alphaContactAngle on water, oil and mercury, static and dynamic | 50 | ~8e-11 |
| damBreak4phaseCN | `CrankNicolson 0.5` | 20 | ~2e-11 |
| damBreak4phaseShaken | tank shaken as a solid body (oscillatingLinearMotion), movingWallVelocity walls, no sub-cycles | 20 | ~6e-12 |
| damBreak4phaseShakenCN | the same with `CrankNicolson 0.5` | 20 | ~5e-12 |

The numbers are the largest difference of every phase fraction, `alphas`,
`p_rgh`, `p`, `U` and `phi` relative to their largest values, over all
written times. Every time is held to 1e-8. Must-fail controls raise the
mercury density by 0.1%, and each must fail. A determinism gate runs
damBreak4phase twice with binary output and requires identical bytes, and a
one-ULP change of the mercury density must change them.
`tests/solvers/test_multiphase_inter.cpp` collapses water and oil columns in
a closed box (fractions bounded and summing to one, each phase's volume kept,
the same determinism checks).

## compressibleMultiphaseInterFoam cases

A case whose `system/controlDict` names
`application compressibleMultiphaseInterFoam;` runs any number of
compressible, non-isothermal, immiscible fluids
(`src/solvers/compressible_multiphase_inter.cpp`), as OpenFOAM's
`compressibleMultiphaseInterFoam` (v1912) does on a static mesh. It shares
the phase-fraction transport, surface tension and contact angles of
[multiphaseInterFoam](#multiphaseinterfoam-cases); the differences:

- **Phases and thermo.** `constant/thermophysicalProperties` lists
  `phases (<name> ...)`, `pMin` and `sigmas`; every phase has its own
  `constant/thermophysicalProperties.<phase>` (`heRhoThermo`, pure mixture,
  `sensibleInternalEnergy`), evaluated at the mixture `T` and `p`, and writes
  `T.<phase>`.
- **Phase fractions** get the dilatation sources of every phase
  (`dgdt.<phase>`, from the last pressure corrector, read back on a restart)
  and the explicit `div(phi) min(alpha, 1)` term. The phases are updated in
  order, each seeing the others' latest values, and their sum is not
  renormalised.
- **Density.** The mixture `rho` follows its own continuity equation
  `ddt(rho) + div(rhoPhi) = 0` in every outer corrector (`rhoPhi` sums each
  phase's flux times its interpolated density); after the pressure
  correctors it is reset to `sum alpha_i rho_i`.
- **Energy.** One temperature equation on `rho` and `rhoPhi` with
  `alphaEff = sum alpha_i alphaEff_i(mut)` (OpenFOAM passes `mut`, not
  `alphat`) and the pressure work and kinetic energy terms times
  `sum alpha_i/Cv_i`; then each phase's thermo and the mixture viscosity
  `mu = sum alpha_i mu_i` are updated (only there, so the momentum equation
  uses the viscosity of the previous temperature equation).
- **Pressure.** The `p_rgh` equation adds
  `sum max(alpha_i, 0)/rho_i (ddt(rho_i) + psi_i correction(ddt(p_rgh)) +
  div(phi, rho_i) - rho_i div(phi))`; then `p = max(p_rgh + rho gh, pMin)`,
  each phase's density moves by `psi_i dp_rgh`, and `p_rgh = p - rho gh`.
- **Turbulence** (RAS, LES) on the mixture density and `rhoPhi`; `alphat`
  must exist (EddyDiffusivity reads it) and is written, though the energy
  equation does not use it.

Refused: fvOptions and MRF (v1912 does not apply them in this solver),
local time stepping, ddt schemes other than Euler, phases with an enthalpy
energy or several species, `twoPhaseTransport`, and alpha sub-cycles
together with more than one outer corrector.

`tests/multiphase/compressible_multiphase_openfoam_validation.sh <build-dir>`
runs OpenFOAM v1912 `compressibleMultiphaseInterFoam` and `vela -strict` on
the damBreak4phase tutorial (2268 cells), with `p_rgh` (DIC-PCG) and `U`
converged to round-off and `T` given a fixed 100 Gauss-Seidel sweeps (its
residual normalisation is meaningless on a nearly uniform temperature):

| case | settings | largest difference |
|---|---|---|
| damBreak4phase | tutorial (4 alpha sub-cycles, PISO 2, maxCo 0.5) to t = 0.1; identical deltaT sequence | ~9e-10 |
| damBreak4phaseAMI | the tank cut by a conformal cyclicAMI pair through its middle, to t = 0.05 | ~2e-9 |
| damBreak4phaseOuter | no sub-cycles, 2 outer correctors, deltaT 1e-3 to t = 0.01 | ~1e-9 |
| damBreak4phaseHotWall | lower wall at 350 K | ~3e-9 |
| damBreak4phaseContactAngle | alphaContactAngle on water, oil and mercury, static and dynamic | ~3e-9 |
| damBreak4phaseRAS | kEpsilon with wall functions (k, epsilon, nut, alphat too) | ~2e-9 |
| damBreak4phaseRestart | both codes continue from OpenFOAM's t = 0.05 to 0.1 | ~1e-9 |

The numbers are the largest difference of every phase fraction, `alphas`,
`p_rgh`, `p`, `U`, `T`, `T.<phase>` and `phi` relative to their largest
values. Every written time is held to 1e-7: the flow is sensitive enough
that OpenFOAM against itself, with `T` changed by one unit in the last
place, differs by 4e-7 after 11 steps without sub-cycles. `dgdt.<phase>` is
not compared, since `pos0` of a phase fraction of +-1e-80 decides it in
cells without that phase. Must-fail controls raise the mercury `rho0` by
0.1%, and each must fail; a determinism gate requires identical bytes from
two runs and different bytes after a one-ULP change of `rho0`.

## driftFluxFoam cases

A case whose `system/controlDict` names `application driftFluxFoam;` runs
two incompressible phases as one mixture whose dispersed phase (sludge)
settles through the continuous one (water) with a drift-flux relative
velocity (`src/solvers/drift_flux.cpp`), as OpenFOAM's `driftFluxFoam`
(v1912) does on a static mesh:

- **Phases.** `constant/transportProperties` lists `phases (<dispersed>
  <continuous>)`; the dispersed phase's dictionary names the mixture
  viscosity model (`transportModel`) and its density, the continuous phase
  is Newtonian (`nu`, `rho`). Only `alpha.<dispersed>` is read.
- **Relative velocity** `Udm` of the dispersed phase, `simple`
  (`(rhoc/rho) V0 10^(-a max(alpha, 0))`) or `general`
  (`(rhoc/rho) V0 (exp(-a m) - exp(-a1 m))`, `m = max(alpha -
  residualAlpha, 0)`), from `<model>Coeffs` (or a shared
  `"(simple|general)Coeffs"`). `Udm` is zero on patches where `U` is
  fixed, slips or partially slips. It is written with the fields.
- **Phase fraction** by MULES, explicit or semi-implicit (`MULESCorr`),
  with sub-cycles, bounded by 0 and `alphaMax` of the viscosity model's
  coefficients (1 when absent). The flux is the mixture flux's scheme
  (`div(phi,alpha)`) plus the relative flux `phir = flux(Udm)`
  (`div(phirb,alpha)`); no interface compression. The eddy viscosity then
  diffuses it (`laplacian(nut, alpha)`, solver `"alpha.*Diffusion"`).
- **Mixture viscosity** from `plastic` (`min(muc + coeff (10^(exponent
  alpha) - 1), muMax)`), `BinghamPlastic` (plastic plus a yield stress
  over the strain rate) or `slurry` (Thomas), on the continuous phase's
  viscosity.
- **Momentum** on the mixture density with the diffusion stress
  `div(tauDm)`, `tauDm = betad Udm Udm + betac Ucm Ucm`; `p_rgh` as
  interFoam's without surface tension.
- **Turbulence**: laminar, or one compressible model on the mixture
  (`kEpsilon`, `buoyantKEpsilon`; `Smagorinsky` and `kEqn` for LES), the
  models OpenFOAM builds for driftFluxFoam.
- **Time step** limited by the flow Courant number `maxCo` only; unlike
  interFoam there is no initial time step from `maxCo`.

MRF zones work as in interFoam (see
[MRF zones in the interFoam family](#mrf-zones-in-the-interfoam-family); the
v1912 mixerVessel2D tutorial itself stops with a floating-point exception in
OpenFOAM). Refused: fvOptions, local time stepping and ddt schemes other
than Euler.

`tests/multiphase/drift_flux_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `driftFluxFoam` and `vela -strict` on the dahl tutorial (8000
cells), with linear solvers at 1e-13, writing every step:

| case | settings | steps | largest difference |
|---|---|---|---|
| dahl | tutorial (BinghamPlastic, simple, buoyantKEpsilon, semi-implicit MULES, PIMPLE 3) | 20 | ~1e-10 |
| dahlAdjustable | adjustTimeStep, maxCo 5 to t = 40; identical deltaT sequence | 66 | ~3e-12 |
| dahlKEpsilon | plain kEpsilon | 20 | ~1e-10 |
| dahlLaminar | laminar | 20 | ~8e-13 |
| dahlPlastic | plastic viscosity, laminar | 20 | ~3e-12 |
| dahlSlurry | slurry viscosity, laminar | 20 | ~3e-12 |
| dahlGeneral | general relative velocity (residualAlpha 5e-4) | 20 | ~3e-10 |
| dahlExplicit | explicit MULES, 3 alpha sub-cycles | 20 | ~3e-10 |
| dahlPredictor | momentum predictor, 2 outer correctors | 20 | ~8e-12 |
| tank3D | the 3-D tutorial (19166 cells, translatingWallVelocity walls, neighbours unsorted within an owner), reconstruct defect emulated (`tensor`) | 2 | ~5e-11 |

The tank3D tutorial does not run in the Debian v1912 build: its
`fvc::reconstruct` defect makes the velocities blow up from the first step
of 0.5 s, so only those two steps are compared (VelaCFD without the
emulation runs the tutorial normally).

The numbers are the largest difference of `alpha.sludge`, `p_rgh`, `p`, `U`,
`phi`, `Udm` (and `k`, `epsilon`, `nut` when turbulent) relative to their
largest values, over all written times. Every time is held to 1e-8.
Must-fail controls raise the sludge density by 0.1%, and each must fail. A
determinism gate runs dahl twice with binary output and requires identical
bytes, and a one-ULP change of the sludge density must change them.

## twoLiquidMixingFoam cases

A case whose `system/controlDict` names `application twoLiquidMixingFoam;`
runs two miscible incompressible liquids
(`src/solvers/two_liquid_mixing.cpp`), as OpenFOAM's `twoLiquidMixingFoam`
(v1912) does on a static mesh:

- **Phases.** `constant/transportProperties` lists `phases (<phase1>
  <phase2>)`, each Newtonian (`nu`, `rho`), and the diffusivity `Dab` with
  the turbulent factor `alphatab`. Only `alpha.<phase1>` is read.
- **Fraction** by explicit MULES only, with sub-cycles (`nAlphaSubCycles`),
  bounded by 0 and 1; the flux is `div(phi,alpha)` alone (no interface
  compression). It is then diffused once per time step,
  `ddt(alpha) - fvc::ddt(alpha) - laplacian(Dab + alphatab nut, alpha) = 0`,
  with the linear solver of the `alpha.<phase1>` dictionary, and the
  diffusive flux joins `rhoPhi`. As OpenFOAM, `nAlphaCorr` is not read.
- **Mixture** density from the fractions; viscosity as interFoam's, but
  formed once per time step from the fraction at its start (before the
  alpha equation), as twoLiquidMixingFoam does.
- **Momentum and `p_rgh`** as interFoam's without surface tension; the
  closed lockExchange tank sets its reference with `pRefPoint`.
- **Turbulence**: laminar, or an incompressible RAS or LES model on the
  mixture viscosity.
- **Time step** from `maxCo` and `maxAlphaCo` (interface cells between
  0.01 and 0.99), with interFoam's initial time step.

Refused: fvOptions (OpenFOAM's solver has none), local time stepping and ddt
schemes other than Euler.

`tests/multiphase/two_liquid_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `twoLiquidMixingFoam` and `vela -strict` on the lockExchange
tutorial (8000 cells), with linear solvers at 1e-13, writing every step:

| case | settings | steps | largest difference |
|---|---|---|---|
| lockExchange | tutorial (laminar, 2 alpha sub-cycles, momentum predictor) to t = 1 | 20 | ~4e-13 |
| lockExchangeAdjustable | adjustTimeStep, maxCo/maxAlphaCo 0.5 to t = 10; identical deltaT sequence | 125 | ~9e-12 |
| lockExchangeOuter | no sub-cycles, no momentum predictor, 2 outer correctors | 20 | ~4e-13 |
| lockExchangeViscous | heavy liquid 100 times more viscous, Dab 1e-4 | 20 | ~1.4e-11 |
| lockExchangeRAS | kEpsilon with wall functions, alphatab 1 | 20 | ~5e-10 |

The numbers are the largest difference of `alpha.sludge`, `p_rgh`, `p`, `U`
and `phi` (and `k`, `epsilon`, `nut` with RAS) relative to their largest
values, over all written times. Every time is held to 1e-8. Must-fail
controls raise the heavy liquid's density by 0.1%, and each must fail. A
determinism gate runs lockExchange twice with binary output and requires
identical bytes, and a one-ULP change of that density must change them.

## twoPhaseEulerFoam cases

A case whose `system/controlDict` names `application twoPhaseEulerFoam;`
runs two compressible phases, each with its own velocity, temperature and
thermophysical model, one dispersed in the other
(`src/solvers/two_phase_euler.cpp`), as OpenFOAM's `twoPhaseEulerFoam`
(v1912) does on a static mesh:

- **Phases.** `constant/phaseProperties` names the two phases; each has a
  `heRhoThermo` model in `thermophysicalProperties.<phase>` with
  `sensibleInternalEnergy`, a `residualAlpha`, an optional `alphaMax` and a
  diameter (`constant` d, `isothermal` d0 (p0/p)^(1/3), or `IATE`, see
  below; as in v1912 the isothermal d is d0 until the first `fluid.correct()`
  of a run, so the start-up interface temperature of phase change uses d0,
  also on a restart). The momentum
  transport of each phase (`constant/turbulenceProperties.<phase>`) is
  laminar (Stokes), a RAS or an LES model, see Turbulence below. Fields: `alpha.<phase1>`
  (`alpha.<phase2>` is 1 - alpha1), `U.<phase>`, `T.<phase>`, `p`, `p_rgh`
  and, when present, `phi.<phase>` and `dgdt`. The mixture `U` and `phi`
  are computed, not read.
- **Phase fraction** by explicit MULES on the mixture flux plus the
  relative flux `phi1 - phi2` (`div(phi,alpha.<phase1>)` and
  `div(phir,alpha.<phase1>)` schemes), with the compressibility source
  `dgdt` of the last pressure corrector, sub-cycles (`nAlphaSubCycles`,
  `nAlphaCorr`) and the boundary fluxes set from each phase's own flux.
- **Momentum.** One equation per phase: the phase stress, the continuity
  error, virtual mass (the other phase's substantive derivative,
  `-Vm (ddt(U) + div(phi, U) - div(phi) U - DDtU_other)`, scaling the
  matrix rows) and the implicit drag `Kd U`. As OpenFOAM, there is no
  momentum predictor: the equations give `H` and `A` to the pressure
  corrector.
- **Energy.** One equation per phase with the pressure work, the kinetic
  energy, the interphase heat transfer `Kh (T_other - T)` (linearised in
  the energy) and gravity work; both are assembled before either is
  solved. As OpenFOAM v1912, the pressure work of both phases uses
  `p ddt(alpha.<phase1>)`.
- **Pressure.** `p_rgh` from the phase-fraction-weighted fluxes, each
  phase's compressibility and the explicit drag of the other phase's flux,
  then the partial-elimination flux and velocity correctors; `p` is
  limited by `pMin`, and each phase's density follows the pressure change.
  `prghPressure` outlets and `fixedFluxPressure` walls and inlets.
- **Interfacial models**, blended `linear`ly between the "1 in 2", "2 in
  1" and (drag only) segregated regimes by the phase fractions, or not
  blended (`none` with a `continuousPhase`: only the models with that
  phase continuous act):
  - drag: `SchillerNaumann`, `Ergun`, `WenYu`, `GidaspowErgunWenYu`
    (Ergun below a continuous fraction of 0.8, Wen-Yu above),
    `GidaspowSchillerNaumann`, `Gibilaro`, `IshiiZuber`, `Lain`,
    `SyamlalOBrien`, `TomiyamaAnalytic` (needs an aspect ratio model) and
    `TomiyamaCorrelated` per ordered pair, with `swarmCorrection` `none`
    or `Tomiyama` (Cs = max(alpha_c, residualAlpha)^(3 - 2 l)); and
    `segregated` (the unordered pair). reactingTwoPhaseEulerFoam and
    reactingMultiphaseEulerFoam cases also have
    `TomiyamaKataokaZunSakaguchi`, `Beetstra` and `Tenneti`, as v1912's
    library; reactingMultiphaseEulerFoam cases also have
    `AttouFerschneider` (`gas`, `liquid`, `solid` phases, `E1`, `E2`; K
    given directly, face K the interpolated K; models that need its CdRe
    are refused, as v1912 stops there);
  - virtual mass: `constantCoefficient` and `Lamb` (Cvm from the aspect
    ratio E; refused with continuousGas, mixtureKEpsilon and population
    balance models, which read Cvm themselves);
  - heat transfer: `RanzMarshall`, `spherical` and (reacting solvers)
    `constantNu`;
  - blending also `hyperbolic` (transitionAlphaScale with
    minContinuousAlpha per phase, or maxDispersedAlpha in
    twoPhaseEulerFoam cases);
  - aspect ratio (for Tomiyama lift's EoH2 and TomiyamaAnalytic drag):
    `constant` (E0), `VakhrushevEfremov` (from the Tadaki number),
    `Tomiyama` (VakhrushevEfremov times max(1 - 0.35 y/d, 0.65), y the
    wall distance) and `Wellek`; `sigma` is read.
- **Time step** from `maxCo` with the relative-velocity Courant number
  `0.5 max(sum |phi1 - phi2|/V) deltaT` included, as OpenFOAM's.
- **MRF** zones (`constant/MRFProperties`), as v1912's solver: each
  phase's momentum gains `(alpha rho + Vm)(Omega x U)` in the zone, `DDtU`
  the acceleration `Omega x U` (not at the start), the fixed boundary
  fluxes are relative to the frames at every pressure corrector, and the
  pressure equation's predicted flux uses the absolute old-time and
  other-phase fluxes and is then made relative. The v1912 `tensor &
  vector` defect that stops OpenFOAM's mixerVessel2D tutorial in its first
  step is described under multiphaseEulerFoam below.
- **fvOptions** of type `scalarSemiImplicitSource` and
  `vectorSemiImplicitSource` (the injection tutorial's), on a phase's
  `U.<phase>` and `e.<phase>` and, for mass, `thermo:rho.<phase>`: as in
  v1912, a mass source enters only the continuity error (so the momentum
  and energy `- Sp(contErr)` terms), not the phase-fraction equation. The
  options may sit in an `options` sub-dictionary, as OpenFOAM reads them.
- **IATE diameter**: the interfacial area concentration `kappai.<phase>`
  is transported with the phase's flux after each phase-fraction solve,
  `ddt(kappai) + div(phi, kappai) - Sp(div(phi), kappai) = -SuSp(R,
  kappai)`, with R the fraction's expansion rate `(1/3)(ddt(alpha) +
  div(alphaPhi))/max(average(alpha + alpha_old), residualAlpha)` less the
  sources; the diameter is `max(6/max(kappai, 6/dMax), dMin)` and is
  written as `d.<phase>`. Sources: `wakeEntrainmentCoalescence` (with the
  pair's `sigma`); `randomCoalescence` and `turbulentBreakUp` are read but,
  as in v1912 (they fill a copy of their result), add nothing.
- **Turbulence** (RAS and LES), corrected once per time step on the final outer
  corrector, after `DDtU`. As v1912, the phase models are never validated
  at the start, so `nut.<phase>` keeps its file values until the first
  correction; the stress is `alpha rho (nut + nu)`, the energy diffusivity
  the thermo's `alphaEff` of `rho nut` (the `alphat.<phase>` files are not
  used).
  - `kEpsilon` in a phase, on that phase's fraction, density and flux, with
    `k.<phase>`, `epsilon.<phase>` and `nut.<phase>` and the usual wall
    functions. Its epsilon production is v1912's `C1 alpha rho GbyNu Cmu k`
    (the velocity gradient, not the wall-function `G`). OpenFOAM divides by
    zero where the phase is absent.
  - `mixtureKEpsilon` (Behzadi et al.) in both phases: one k and epsilon
    equation for the mixture, with the gas (the first phase) doing the
    work, the effective gas density `rho_g + Cvm rho_l`, the gas response
    `Ct2` and the Lahey bubble-induced source of the (gas in liquid)
    SchillerNaumann drag. As v1912, `km` and `epsilonm` are built from the
    liquid's `k` and `epsilon` in the first correction, with their patch
    types (a fixed value where epsilon has a wall function, inletOutlet on
    the mixture flux `phi`); start-time `km` and `epsilonm` files are not
    read. `km`, `epsilonm`, `Ct2` and `rhom` are written.
  - LES `continuousGasKEqn` (the gas) and `NicenoKEqn` (the liquid):
    OpenFOAM's one-equation `kEqn` in each phase, with k relaxed towards
    the other phase's where the phase's own fraction is below
    `alphaInversion` (0.7 gas, 0.3 liquid), at the rate `(alphaInversion -
    alpha) rho min(Ce sqrt(k_other)/delta, 1/deltaT)`; Niceno adds the
    bubble-induced source `alpha rho Cp |Ur|^2 K/rho` (K of the gas-in-liquid
    drag) and the viscosity `Cmub d_gas alpha_gas |Ur|`. Each needs a model
    with k in the other phase. The gas is corrected first, so it sees the
    liquid's k of the previous step.
  - RAS `kOmegaSSTSato` (the liquid): kOmegaSST with Sato's
    bubble-induced viscosity added to nut before the wall functions,
    `(1 - exp(-yPlus/16))^2 Cmub d_gas alpha_gas |U - U_gas|` with
    `yPlus = betaStar^(1/4) y sqrt(k)/nu` and `Cmub` 0.6 by default.
  - RAS `LaheyKEpsilon` (the liquid) and `continuousGasKEpsilon` (the
    gas): kEpsilon in each phase, with k and epsilon relaxed towards the
    other phase's where the phase's own fraction is below `alphaInversion`
    (0.3 liquid, 0.7 gas), at the rate `(alphaInversion - alpha) rho
    min(epsilon_other/k_other, 1/deltaT)`. Lahey adds the bubble-induced
    sources `alpha rho bubbleG` (k) and `alpha rho C3 epsilon bubbleG/k`
    (epsilon), `bubbleG = Cp (|Ur|^3 + (CdRe nu_l/d_g)^(4/3) |Ur|^(5/3))
    alpha_g/d_g` with the CdRe of the (gas in liquid) drag, and the
    viscosity `Cmub d_gas alpha_gas |Ur|`. As in v1912, Lahey's `C3`
    defaults to kEpsilon's (0), not to C2. continuousGas's stress uses
    `nuEff = blend nut + (1 - blend) rhoEff nutEff/rho + nu`, `blend =
    clamp((alpha - 0.5)/(alphaInversion - 0.5), 0, 1)`, `rhoEff = rho_g +
    (Cvm + 3/20) rho_l`, with `nutEff = omega nut_liquid` written as
    `nutEff.<gas>`. v1912's `omega` is `(1 - x)/(1 + x)` with `x =
    min(exp(min(theta_l/theta_g, 50)), 1)`, which is 1, so `nutEff` is 0
    (its fixed-value patches, the nut wall functions, keep their start
    values, since `nutEff = ...` does not assign them). Each model needs a
    k-epsilon model in the other phase; Lahey the (gas in liquid) drag,
    continuousGas the (gas in liquid) virtual mass.
  - LES `Smagorinsky` in a phase, and `SmagorinskyZhang` (Smagorinsky
    plus Niceno's `Cmub d_gas alpha_gas |Ur|` viscosity) for the liquid.
  - RAS `kOmegaSST` and LES `kEqn` in a phase, the single-phase models on
    the phase's fraction, density and flux (`omega.<phase>`, the wall
    distance from `wallDist`). Like kEpsilon, kEqn's equation vanishes
    where the phase is absent, and OpenFOAM then divides by zero.
  - RAS `phasePressure` for a granular phase: no stress (`nut` zero), the
    particle pressure gradient `pPrime = g0 min(exp(preAlphaExp (alpha -
    alphaMax)), expMax)` (zero on the boundaries) as the flux
    `interpolate(rAU pPrime) snGrad(alpha) |Sf|` in the pressure
    corrector. With `implicitPhasePressure yes` (in the `alpha.*` solver
    dictionary) the phase-fraction equation adds the same diffusion,
    `interpolate(rAU1 pPrime1 + rAU2 pPrime2)` of the last pressure
    corrector, to the relative flux before MULES and implicitly after it
    (`laplacian(alpha1f alpha2f pPrimeByA, alpha1)`, the `bounded`
    schemes), once a pressure corrector has run.
  - RAS `kineticTheory` for a granular phase: the
    granular temperature `Theta.<phase>` from its transport equation
    (production by the particle stress, the granular pressure work as a
    SuSp term, collisional dissipation, and the drag's damping J1 and
    fluctuation source J2), then the particle viscosity, the bulk
    viscosity `lambda` and the JohnsonJackson frictional viscosity
    `nuFric.<phase>` (nut limited by `maxNut`). Its stress is `-laplacian(rho
    nut, U) - div(rho nut dev2(T(grad U)) + rho lambda div(phi) I)` (not
    weighted by the fraction, as v1912) and its `pPrime` (Lun granular
    pressure derivative times Theta plus the frictional one) acts as
    phasePressure's. With `equilibrium on` Theta is algebraic instead
    (dissipation = production, v1912's Eq. 4.14, assigned to the field so
    fixed-value patches keep theirs) and the conductivity follows it. All
    v1912 submodels: viscosity `Gidaspow`, `Syamlal`, `HrenyaSinclair`
    (with the length `L`) or `none`, conductivity `Gidaspow`, `Syamlal` or
    `HrenyaSinclair`, granular pressure `Lun` or `SyamlalRogersOBrien`,
    radial distribution `SinclairJackson`, `CarnahanStarling` or
    `LunSavage`, friction `JohnsonJackson`, `Schaeffer` (`0.5 pf
    sin(phi)/rho/sqrt(tr(D)^2/3 - II(D))` above `alphaMinFriction`, `pf
    sin(phi)/rho/|snGrad U|` on the walls) or `JohnsonJacksonSchaeffer`
    (JohnsonJackson's pressure, Schaeffer's viscosity). Wall conditions
    `JohnsonJacksonParticleSlip` (partial slip with the fraction
    `c/(c + deltaCoeffs)` from the specularity coefficient) and
    `JohnsonJacksonParticleTheta` (mixed, or the fixed gradient for a
    restitution coefficient of 1) use the model's `gs0`, `kappa`, `nut` and
    `nuFric` of the step's start, as v1912. Patches of the partial-slip
    family fix the phase flux and ignore assignments, as OpenFOAM's.
- **Lift, wall lubrication and turbulent dispersion** (no v1912 tutorial
  uses them), each per ordered pair and blended as the drag is (the
  `lift`, `wallLubrication` and `turbulentDispersion` blending entries, or
  `default`). The lift and wall-lubrication force densities `F` (with
  `F = alpha_d Fi`, blended as `F12 (1 - f1) - F21 f2`) enter the pressure
  corrector as the fluxes `flux(rAU1 F)` and `-flux(rAU2 F)`; turbulent
  dispersion is a diffusivity `D` of the phase fraction (blended `D12 (1 -
  f1) + D21 f2`) added to the particle pressure's, `interpolate(rAU_i (D +
  pPrime_i)) snGrad(alpha1) |Sf|`.
  - Lift `constantCoefficient` (`Cl`) and `Tomiyama` (from the Eotvos
    number of the bubble's `d/cbrt(E)`, E from the pair's aspect ratio):
    `Fi = Cl rho_c (Ur x curl(U_c))`, the curl from the `curl(U.<phase>)`
    gradient scheme.
  - Wall lubrication `Antal` (`Cw1`, `Cw2`), `Frank` (`Cwd`, `Cwc`, `p`) and
    `Tomiyama` (v1912 reads its `D` from `Cwd`), with the wall distance and
    normal of `wallDist` (`method meshWave; nRequired yes;` in fvSchemes).
  - Turbulent dispersion `constantCoefficient` and `LopezDeBertodano`
    (`Ctd`), `Burns` (`sigma`, `residualAlpha`) and `Gosman` (`sigma`), from
    the continuous phase's `k` (and `nut`; Burns and Gosman also the pair's
    drag), so they need a RAS or LES model in that phase.
- **`faceMomentum yes`** (v1912's pUf corrector): momentum equations
  without time derivative or drag, face coefficients `rAUf` with the time
  derivative, virtual mass (`Vmf`) and drag (`Kdf`) on the faces, lift and
  wall lubrication as face fluxes, turbulent dispersion and phase pressure
  through `interpolate(D + pPrime)`, partial elimination of the face drag in
  the phase fluxes and velocities reconstructed from them. The outlet faces'
  `alphaRhof0` uses alpha1's old boundary as v1912 creates it (evaluated
  at the first phase-fraction solve, not the file's values).
- **Sensible-enthalpy phases** (`energy sensibleEnthalpy`): `-alpha dpdt` in
  place of the pressure work. As in v1912 the two phases share one `dpdt`
  field, `fvc::ddt(p)` at the end of each pressure corrector when either
  thermo has `dpdt`, so a phase with `dpdt no` still gets the term; in the
  first time step p's old time is created there from the corrected p.
- **`transonic yes`** (all Euler pressure correctors with a PIMPLE
  `transonic` switch: twoPhaseEulerFoam and the reacting 2-phase and N-phase
  solvers, pU and faceMomentum): each compressible phase's part becomes
  `e + correction((alpha/rho)(psi ddt(p_rgh) + div(phid, p_rgh) -
  Sp(div(phid), p_rgh)))` with `phid.<phase> = interpolate(psi) phi_i`,
  relaxed with p_rgh's equation factor; the pressure matrix is asymmetric
  (use PBiCGStab or GAMG), the `div(phid.<phase>,p_rgh)` scheme must not be
  a corrected one (linearUpwind, LUST: OpenFOAM refuses to scale those
  matrices too). Cyclic and decomposed meshes work (gates
  bubbleColumnCyclicTransonic and the parallel bubbleColumnReactingTransonic).
  multiphaseEulerFoam has no transonic form in v1912.
- **`limitTemperature` with `phase`** (fvOptions; all three Euler solvers
  with fvOptions): clips the phase's energy after its solve to the values of
  `min`/`max` at the phase's pressure (`selectionMode all` also the boundary
  values); the energy equations also take the options' constraints before
  their solves. Gates bubbleColumnLimitT in the three scripts (~5e-10).
- **Local time stepping** (`ddtSchemes { default localEuler; }`;
  reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases, as in
  v1912 where twoPhaseEulerFoam has none): each step sets
  `rDeltaT = max(1/maxDeltaT, sum(maxPhi)/(2 maxCo V))` (PIMPLE `maxCo`
  default 0.2, `maxDeltaT` default great) with `maxPhi` the largest phase
  flux magnitude per face, then smooths it with `rDeltaTSmoothingCoeff`
  (default 0.02). Every time derivative (phase continuity, MULES and its
  sub-cycles, momentum, virtual mass, energy and pressure work, the
  pressure correctors' compressibility, `rAU` and `ddtCorr`) uses the local
  time step; with `faceMomentum` the faces use the interpolated `rDeltaT`.
  Population balances, IATE, multi-component phases and phase change, wall
  boiling, phase turbulence (mixtureKEpsilon, kineticTheory with
  Johnson-Jackson walls, phasePressure) and implicitPhasePressure work with
  it. v1912 has no face form in the N-phase solver, so N-phase
  `faceMomentum` with local time stepping is refused. Cyclic patches and
  decomposed runs (processor and processorCyclic patches) work: the
  smoothing's face-cell wave crosses them in OpenFOAM's order (every
  coupled face starts with its owner's value; cyclic halves, then processor
  patches exchange their changed faces before the first sweep and after
  every cell-to-face sweep). Reacting phases integrate their chemistry over each
  cell's `1/rDeltaT`, capped by the combustion model's
  `maxIntegrationTime` when given. Gates
  bubbleColumnLTS(Face), bubbleColumnIATELTS, bubbleColumnEvaporatingLTS,
  bubbleColumnPolydisperseLTS, fluidisedBedLTS, LBendLTS,
  bubbleColumnReactingLTS, bubbleColumnCyclicLTS and column3PhaseLTS
  (~1e-10); decomposed: bubbleColumnReactingLTS (4 ranks) and
  bubbleColumnReactingCyclicLTS (2 ranks, processorCyclic) in
  `tests/parallel/parallel_validation.sh`.
- **`interstitialInletVelocity`** inlet: `U = inletVelocity/alpha` with
  the face value of the fraction named by `alpha`, updated, as OpenFOAM's,
  when the momentum equations are constructed (before the drag) and
  carried to the phase's fixed boundary flux at each pressure corrector.

Refused: other phase turbulence models (other LES models),
other lift, wall-lubrication and turbulent-dispersion models, other drag, virtual mass, heat transfer, blending
and diameter models, fvOptions other than the semi-implicit sources and
`limitTemperature` (which needs its `phase` entry, as in v1912),
ddt schemes other than Euler, `CrankNicolson` (below) and localEuler (above), and coupled patches other than `cyclic`,
`cyclicAMI` and `cyclicPeriodicAMI` (cyclicACMI and the like). Plain `cyclic` patches and decomposed runs
(`mpirun -np N vela -parallel`, processor and processorCyclic patches) work
in every Euler mode (twoPhaseEulerFoam, the reacting 2-phase and N-phase
solvers, multiphaseEulerFoam; with or without `faceMomentum`, laminar or
with per-phase turbulence). The gates' `bubbleColumnCyclic*` cases turn the
column's side walls into a cyclic pair
(`tests/multiphase/euler_cyclic_variant.py`) and match OpenFOAM to 1e-9;
`tests/parallel/parallel_validation.sh` runs bubble columns of all four
solvers decomposed (cut through the column, the interface and a cyclic
pair) against OpenFOAM's own decomposed runs and VelaCFD's serial run.
On cyclicAMI patches the ddt flux correction is zero, as in v1912 (its
`phiCorrCoeff` / `ddtCouplingCoeff`); the gates' `bubbleColumnAMI` cases
cut the column in two with a conformal cyclicAMI pair
(`tests/multiphase/ami_cut.sh`) and match OpenFOAM to ~1e-8 in all four
solvers (bubbleColumnAMIFace: with `faceMomentum`).
Decomposed runs of the other features (RAS, IATE, population balance,
thermal phase change and wall boiling, fvOptions sources, MRF without a
zone next to a processor patch, damBreak4phase) were checked against
OpenFOAM's decomposed runs too (1e-7 or better). The Schaeffer frictional
viscosity takes the coupled evaluation of its cell values on cyclic and
processor patches; the gate's LBendFriction case (seeded LBend, 4
processes) matches VelaCFD's serial run to 5e-9 and OpenFOAM's decomposed
run to 2e-7 (OpenFOAM's decomposed run itself differs from its serial run
by 2e-7, which VelaCFD's serial run matches to 3e-9). MRF zones next to
cyclic and processor patches work too (gate cases bubbleColumnReactingMRF,
decomposed, and bubbleColumnCyclicMRF).

**Crank-Nicolson.** With `ddtSchemes { default CrankNicolson <psi>; }`
every time derivative of the laminar solver is off-centred as v1912's:
`ddt(alpha, rho, U)` and the virtual mass's `ddt(U)` in the momentum
equations, `ddt(alpha, rho, e)`, `ddt(alpha, rho, K)` and the pressure work's
`ddt(alpha.<phase1>)` in the energy equations, `ddt(alpha, rho)` in the
continuity errors, `ddt(alpha.<phase>)` and `ddt(p_rgh)` in the pressure
equation's compressibility terms, `ddt(p)` (dpdt) and `ddt(U)` in DDtU.
Each `ddt0(...)` field advances at every use after the step that created
it, so the terms used several times per step (the pressure work's
`ddt(alpha.<phase1>)` three times per outer corrector) advance it each
time, as in v1912. `ddt0(U.<phase>)` is created by createDDtU at the start,
so the virtual mass is off-centred from the first step. The old-old levels
appear where v1912 creates them (U, alpha, rho and e at the first
momentum equation; K and p at their second step), and with two or more
alpha sub-cycles v1912's sub-cycle stores alpha.<phase1>'s old levels again,
so its old-old level is the old one (or sub-step n - 2's result) and
`ddt0(alpha.<phase1>)` stays zero: VelaCFD does the same. The
pressure-equation terms that v1912 keeps Euler (the residual-alpha
`rho/deltaT` terms and `ddtPhiCorr`) stay Euler. Restarts read and write
the `ddt0(...)` fields and `alpha.<phase>_0`, `U.<phase>_0`, `p_rgh_0` and
`p_0`; with `p_0` the phase densities' old-old level after the first step
is rho(p_0, T), as v1912's thermo builds its old levels from it.
`CrankNicolson` is refused with phase turbulence, kinetic theory, phase
pressure, IATE, coupled patches and decomposed runs.

`tests/multiphase/two_phase_euler_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `twoPhaseEulerFoam` and `vela -strict` on the laminar
bubbleColumn tutorial (1875 cells), with linear solvers at 1e-13:

| case | settings | t | largest difference |
|---|---|---|---|
| bubbleColumn | tutorial (3 outer correctors, 2 alpha sub-cycles) | 0.1 | L2 ~6e-6 |
| bubbleColumnLinear | as bubbleColumn, linear convection of e, K and the pressure work | 0.1 | ~8e-9 |
| bubbleColumnFace, TomiyamaFace, BurnsFace, MRFFace | faceMomentum yes on bubbleColumnLinear (0.025 s), Tomiyama lift/wall lubrication (0.02), Burns dispersion with kEpsilon (0.01), MRF (0.01) | | ~1e-9..1e-8 |
| fluidisedBedFace, fluidisedBedKineticTheoryFace | faceMomentum yes on the fluidised beds | 0.002, 0.001 | ~1e-7, ~2e-8 |
| bubbleColumnTransonic(Face) | as bubbleColumnLinear (Face: 0.025 s) with transonic yes, div(phid.*,p_rgh) upwind, PBiCGStab p_rgh | 0.1, 0.025 | ~1e-8 |
| bubbleColumnLimitT | as bubbleColumnLinear with limitTemperature on both phases (air held at 320 K, water above 345 K) | 0.1 | ~5e-10 |
| bubbleColumnEnthalpy | as bubbleColumnLinear with hConst sensible-enthalpy air (dpdt) and water (dpdt no) | 0.1 | ~1e-11 |
| bubbleColumnAdjustable | as bubbleColumnLinear, maxCo 0.1; identical deltaT sequence | 0.1 | ~1.4e-9 |
| bubbleColumnCN | as bubbleColumnLinear with `CrankNicolson 0.5` (0.9 makes the column unstable within 0.03 s in OpenFOAM itself) | 0.05 | ~7e-9 |
| bubbleColumnSimple | 1 outer and 2 pressure correctors, no sub-cycles, constant air diameter, no virtual mass, no segregated drag | 0.03 | ~1.3e-9 |
| bubbleColumnInjection | as bubbleColumnLinear, the injection tutorial's air mass, momentum and energy point sources from t = 0.02 | 0.1 | L2 ~4e-6 |
| bubbleColumnOuter | as bubbleColumnLinear, 3 outer correctors with the 2 alpha sub-cycles | 0.05 | ~3e-13 |
| bubbleColumnMRF | as bubbleColumnLinear with an MRF zone (omega 2 rad/s) on a box in the column | 0.01 | L2 ~3e-7 |
| bubbleColumnKEpsilon | RAS tutorial with kEpsilon in both phases, 1% of each phase in the other, linear energy | 0.015 | ~1.6e-8 |
| bubbleColumnMixtureKEpsilon | RAS tutorial (mixtureKEpsilon), linear energy | 0.05 | ~3.4e-8 |
| bubbleColumnLES | LES tutorial (continuousGasKEqn, NicenoKEqn), linear energy and k convection | 0.05 | ~9e-9 |
| bubbleColumnIATE | laminar bubbleColumnIATE tutorial (IATE air diameter), linear energy and kappai convection | 0.1 | ~1.2e-8 |
| bubbleColumnSmagorinskyZhang | as bubbleColumnLES with Smagorinsky (air) and SmagorinskyZhang (water) | 0.05 | ~2e-8 |
| bubbleColumnLahey | as bubbleColumnKEpsilon with LaheyKEpsilon (water) and continuousGasKEpsilon (air), air fraction within [0.01, 0.75], PBiCGStab for k, epsilon and e, 1 ms steps | 0.004 | ~5e-8 |
| bubbleColumnKOmegaSST | as bubbleColumnKEpsilon with kOmegaSST in both phases | 0.015 | ~1.2e-8 |
| bubbleColumnKOmegaSSTSato | as bubbleColumnKOmegaSST with kOmegaSSTSato in the water | 0.015 | ~2e-8 |
| bubbleColumnKEqn | as bubbleColumnLES with kEqn (water) and Smagorinsky (air), fractions within [0.01, 0.99]; two steps (one ULP moves OpenFOAM's own velocities by 1e-7 after four) | 0.01 | ~1e-9 |
| bubbleColumnLift | as bubbleColumnLinear with constantCoefficient lift and Antal wall lubrication on the air bubbles | 0.02 | ~1.3e-8 |
| bubbleColumnTomiyama | as bubbleColumnLinear with Tomiyama lift and Frank wall lubrication on the bubbles, constantCoefficient lift and Tomiyama wall lubrication on the water droplets | 0.02 | ~8e-9 |
| bubbleColumnDragG | Lamb virtual mass, spherical heat transfer, hyperbolic blending (interfacial_variant.py g) | 0.02 | ~2e-8 |
| bubbleColumnDragA, B, C | bubbleColumnLinear with the other drag models (interfacial_variant.py: IshiiZuber + Tomiyama swarm / Lain, TomiyamaAnalytic / SyamlalOBrien, TomiyamaCorrelated / GidaspowSchillerNaumann) and VakhrushevEfremov, Wellek and Tomiyama aspect ratios; A and B with Tomiyama lift | 0.02 | ~1e-8 |
| bubbleColumnBurns | as bubbleColumnKEpsilon with Burns (air in water) and LopezDeBertodano (water in air) turbulent dispersion | 0.01 | ~8e-10 |
| bubbleColumnGosman | as bubbleColumnKEpsilon with Gosman (air in water) and constantCoefficient (water in air) turbulent dispersion | 0.01 | ~1e-9 |
| fluidisedBedKineticTheory | RAS fluidisedBed tutorial (particles kineticTheory, air kEpsilon), linear energy, Theta solved to 1e-18 | 0.001 | ~2e-8 |
| fluidisedBedKTHrenyaSinclair | the same with HrenyaSinclair viscosity and conductivity, LunSavage radial distribution, JohnsonJacksonSchaeffer friction | 0.001 | ~1e-9 |
| fluidisedBedKTEquilibrium | the same with `equilibrium on` (three steps: the algebraic Theta of the nearly empty cells above the bed amplifies round-off ~30x per step) | 0.0006 | ~3e-8 |
| fluidisedBed | laminar fluidisedBed tutorial (particles with phasePressure and implicitPhasePressure, GidaspowErgunWenYu drag, no blending, interstitialInletVelocity inlet), linear energy | 0.002 | ~1.5e-7 (dgdt; the rest ~2e-8) |

The numbers are the largest difference of `alpha.air`, `p_rgh`, `p`,
`U.air`, `U.water`, `T.air`, `T.water`, `phi.air`, `phi.water` and `dgdt`
relative to their largest values (and the turbulence fields: `k`,
`epsilon` and `nut` of both phases, `km`, `epsilonm`, `Ct2` and `rhom`).
The RAS cases stop early because the tutorial's `limitedLinearV`
momentum convection amplifies round-off as in bubbleColumn. The linear-energy cases are held to 1e-7
at every written time: the air is light and the pressure 1e5 Pa, so the
round-off of the pressure solution reaches the air velocity as about 1e-10
per step. The tutorial case is held to 1e-4 in the L2 norm: the air's
energy starts uniform, and `limitedLinear`'s limiter on a uniform field
follows the last bit of each value, so OpenFOAM's own temperature varies by
1e-4 K from cell to cell there after the second outer corrector. In the
same way the single-outer-corrector variant amplifies round-off: OpenFOAM's
own velocities move by 5e-5 at t = 0.1 when the water density changes by
one unit in the last place, so that case stops at 0.03. Two cases are held
in the L2 norm for the same reason. Once the injection starts, round-off
grows a few hundred-fold in the next step in the water above the plume (one
ULP of the water density moves OpenFOAM's own velocities by 2e-7 there), so
bubbleColumnInjection is held to 2e-5. With the rotating zone, round-off
grows about 50-fold per step in both codes (OpenFOAM's own one-ULP change
gives 4e-10 after one step and 6e-6 after three), so bubbleColumnMRF
compares two steps, held to 1e-6. Must-fail controls
raise the water density by 0.1%, and each must fail. A determinism gate
runs bubbleColumn twice with binary output and requires identical bytes,
and a one-ULP change of that density must change them.

`tests/solvers/test_two_phase_euler.cpp` collapses a water column in a
closed air-filled box with every interfacial model of the tutorial (bounded
fraction, water volume kept, the column spreads, determinism) and checks
that an unimplemented drag model is refused.

## reactingTwoPhaseEulerFoam cases

A case whose `system/controlDict` names `application reactingTwoPhaseEulerFoam;`
and whose `constant/phaseProperties` names `type basicTwoPhaseSystem;` runs
the Euler-Euler two-phase solver (`src/solvers/two_phase_euler.cpp`) with
OpenFOAM v1912 reactingEulerFoam's algorithm, which differs from
`twoPhaseEulerFoam`'s in these places:

- **Blending** by the continuous fractions: `linear` reads
  `minFullyContinuousAlpha.<phase>` and `minPartlyContinuousAlpha.<phase>`;
  a model is `K_seg (1 - f1 - f2) + K_1in2 f1 + K_2in1 f2`, with f1 from
  the second phase's fraction and f2 from the first's (`none` with
  `continuousPhase` gives 1 or 0). The drag is zero on the boundary faces
  where the first phase's flux is fixed.
- **Momentum**: the phase equation has `fvm::SuSp(-contErr, U)`; the drag
  (implicit) and virtual mass enter the matrix before it is relaxed.
- **Pressure**: the drag is computed again after the energy equations for
  the partial-elimination correctors, while the explicit drag flux keeps
  the momentum equations' drag; the ddt flux correction filters each phase
  by its own face-averaged fraction.
- **Energy**: the kinetic energy has no old-time level (its time
  derivative is the change of `alpha rho`), the pressure work uses the
  phase's own fraction, the heat transfer and gravity work are added before
  relaxation, and the Ranz-Marshall Prandtl number uses `Cpv`.
- **segregated drag** limits the fractions by their residual values.
- **Lift and wall lubrication** enter as explicit force fluxes
  `flux(rAU F)` in each phase's buoyancy flux, blended by f1 (the "1 in
  2" model) and f2, zero where the first phase's flux is fixed. Lift
  models: `constantCoefficient`, `Tomiyama`, `LegendreMagnaudet`, `Moraga`
  (v1912 clamps its Reynolds number to 18800 and Sr^2 to 0.04 for every
  cell, because it applies `min(1200)` before `max(18800)`), and
  `wallDamped` (`none`, `linear`, `cosine` or `sine` damping). Wall
  lubrication: `Antal`, `Frank`, `Tomiyama`; the wall values of the force
  are those of the wall cells. v1912 applies both forces in the
  orientation of the phase pair as its first model table named it
  (`surfaceTension`, then `aspectRatio`, `drag`, ... in hash-table order),
  while each blended model takes the orientation of its own table: where
  the two differ (e.g. `(water and air)` in surfaceTension with an
  `(air in water)` lift) the force changes sign. Vela reproduces this.
- **Phase turbulence** is corrected once per time step, after the final
  pressure corrector. Each phase's energy equation uses `alphat` =
  `rho nut/Prt` (the `alphat.<phase>` file; `compressible::alphatWallFunction`
  walls with their own `Prt`), refreshed before every energy corrector and
  whenever a model updates `nut` (for mixtureKEpsilon only the liquid's, as
  v1912). Isothermal diameters are evaluated once per outer corrector, at
  its start, so the turbulence after the pressure corrector sees the
  diameter of the pressure before it.
- **Turbulent dispersion** (`constantCoefficient`, `LopezDeBertodano`,
  `Burns`, `Gosman`) enters each phase's buoyancy flux as
  `interpolate(rAU D) snGrad(alpha)|Sf|`, D blended by f1 (the "1 in 2"
  model) plus f2, zero where the first phase of the turbulentDispersion
  table has a fixed flux; the fraction is that of the first phase of the
  pair as the first model table named it (as for lift).
- **Sensible enthalpy** phases (`sensibleEnthalpy`, `hConst` or `hRefConst`)
  add `- alpha dpdt` to their energy equation when the thermo has `dpdt`
  (the default), `dpdt = ddt(p)` being updated after each pressure
  corrector from the pressure at the start of the time step. `hRefConst`
  and `eRefConst` measure the energy from `Tref` (`Cp (T - Tref) + Href`).
- **Thermal phase change** (`type thermalPhaseChangeTwoPhaseSystem`): each
  side of the interface has its own heat transfer model
  (`heatTransfer.<phase>` tables: `RanzMarshall`, `spherical`,
  `constantNu`) to the interface temperature `Tf`. At the start of each
  energy corrector, with the saturation temperature (`constant` or
  `Antoine`) and the latent heat `L` from the phases' enthalpies, the
  interfacial mass transfer becomes `iDmdt = (H1(0) (Tsat - T1) + H2(0)
  (Tsat - T2))/L` (relaxed by `relaxationFactors/fields/iDmdt`, which is
  required) and `Tf = (H1 T1 + H2 T2 + iDmdt L)/(H1 + H2)`. The mass
  transfer enters the energy equations (with the enthalpy at `Tf` and the
  kinetic energy difference), the momentum equations (`dmdt U_other -
  Sp(dmdt, U)` on the receiving side) and the pressure equation
  (`dmdt/rho` per phase). `phaseChange off` keeps the two-resistance heat
  transfer without mass transfer. `iDmdt.<pair>` and `Tf.<pair>` are
  written (pair name as v1912, e.g. `steamAndWater`). The saturation model
  may also be `function1` (`Tsat` as a Function1 of `p`, such as the
  wallBoiling tutorials' `csvFile` table) or `polynomial` (`Tsat` from the
  eight coefficients `C<8>` in powers of `p`; v1912's `AntoineExtended` and
  `ArdenBuck` have no `Tsat`).
- **Wall boiling** (the wallBoiling tutorials): `alphat.<phase>` walls may
  be `compressible::alphatPhaseChangeJayatillekeWallFunction` (the
  Jayatilleke thermal wall law for the convective alphat, from the wall
  heat flux of the previous values) or
  `compressible::alphatWallBoilingWallFunction`, the RPI heat flux
  partitioning: on the liquid side `Lavieville`, `phaseFraction`, `linear`
  or `cosine` partitioning, `LemmertChawla` nucleation sites,
  `TolubinskiKostanchuk` or `KocamustafaogullariIshii` (contact angle
  `phi`, the pair's constant surface tension) departure diameter and `Cole`
  departure frequency
  give the quenching heat flux and the evaporation rate `dmdt` per wall face
  (both relaxed by `relax`, a Function1 of time); on the vapour side the
  convective alphat weighted by `1 - fLiquid`. With all six of
  `LeidenfrostModel` (`Spiegler`), `CHFModel` (`Zuber`), `CHFSubCoolModel`
  (`HuaXu`), `MHFModel` (`Jeschar`), `TDNBModel` (`Schroeder`) and
  `filmBoilingModel` (`Bromley`) the transition and film boiling regimes
  are added as in v1912: between the departure-from-nucleate-boiling and
  Leidenfrost temperatures the wall flux blends the critical and minimum
  heat fluxes, above the Leidenfrost temperature Bromley's film
  coefficient (with radiation) sets the evaporation and alphat. A partial
  set of these models is reported and ignored, as v1912 ignores it. The wall
  evaporation enters the pair's mass transfer as `wDmdt.<pair>` (momentum,
  energy and pressure equations, with `iDmdt`) and the liquid energy as
  the latent heat `wMDotL.<pair>`; both are written. The wall temperature
  conditions `fixedMultiPhaseHeatFlux` (the heat flux `q` shared by all
  phases at the wall, relaxed by `relax`, at least `Tmin`) and
  `copiedFixedValue` (another field's wall values) come with it. As in
  v1912 the wall functions update with alphat at the start of every
  energy corrector and after each turbulence correction, and the energy
  and temperature conditions update once per energy corrector.
- **linearTsub diameter** (both reacting Euler solvers): the dispersed
  phase's `d.<phase>` is linear in the subcooling `Tsub = T_liquid -
  Tsat(p)` of `liquidPhase`, `max(d1, min(d2, (d1 (Tsub - Tsub2) + d2 (Tsub
  - Tsub1))/(Tsub2 - Tsub1)))` (defaults d1 0.15 mm, Tsub1 13.5 K, d2
  1.5 mm, Tsub2 0), with the thermal phase change's saturation model; it
  is recomputed in every `fluid.correct()` (each outer corrector and the
  end of each energy corrector) and stays `d1` without a saturation model.
  Refused with interface composition phase change (v1912 takes Tsat from
  whichever species' saturation model registered first).
- **IATE diameter** (the bubbleColumnIATE and wallBoilingIATE tutorials):
  the dispersed phase's `kappai.<phase>` is transported with the
  dilatation of the phase, its continuity error included, and alphaAv =
  max(0.5 average(alpha + alpha0), residualAlpha); the sources act in list
  order: `wakeEntrainmentCoalescence`, `randomCoalescence` and
  `turbulentBreakUp` (both active here, unlike twoPhaseEulerFoam's copy;
  Ut from the other phase's k, zero for a laminar phase), `phaseChange`
  (`iDmdt` of `pairName`) and `wallBoiling` (the other phase's boiling walls'
  `dmdt` and departure diameters). As v1912, `fluid.correct()` solves
  `kappai` again after each energy corrector.
- **Multi-component phases** (`multiComponentPhaseModel`, two-phase and
  multiphase systems; `multiComponentMixture` with sutherland/janaf/perfectGas
  species, or const transport with hConst or eConst and perfectGas,
  perfectFluid, rhoConst or incompressiblePerfectGas, such as a liquid
  with dissolved gas, mixed with OpenFOAM's mass-weighted `+=`): the mass fraction equations of the active species are solved
  after the phase fractions (convection `div(alphaRhoPhi.<phase>,Yi)`,
  diffusion `interpolate(alpha) interpolate(muEff/Sct)`, the residual-alpha
  stabilisation from `solvers/Yi/residualAlpha`). Before each thermo update
  the inert specie takes the remainder `1 - sum Y` (or, without one, every
  fraction is normalised), then the fractions are clipped at zero.
- **Isothermal phases** (`pureIsothermalPhaseModel`,
  `multiComponentIsothermalPhaseModel`): no energy equation; after the
  composition the energy is reset to `he(p, T)` and the thermo corrected
  with the temperature kept (v1912's IsothermalPhaseModel), so T stays at
  its start values while the other phases exchange heat with the phase.
- **Phase transfer** (`phaseTransfer`, the `deposition` model): droplets
  deposit onto a surface phase at
  `1.5 efficiency rho_d alpha_d alpha_s/d_s |U_d - U_s|`, blended like
  the other pair models (the "and" model's weight `1 - f1 - f2`, its own
  `phaseTransfer` blending or the default) and recomputed after every
  phase correction. The rate enters the pressure equation and, with the
  momentum and energy the mass carries, the phases' momentum and energy
  equations, in pU and faceMomentum, two-phase and multiphase basic and
  population-balance systems. As in v1912, the sign the momentum and
  energy equations see flips when the table names the pair in the other
  order than the stored pair. Refused with phase change systems and
  multi-component phases.
- **Reacting phases** (`reactingPhaseModel`): a
  multi-component phase with finite-rate chemistry from
  `chemistryProperties.<phase>` (the reactingFoam reactions, EulerImplicit
  and ODE solvers) and the `laminar`, `PaSR` or `EDC` combustion model of
  `combustionProperties.<phase>` (PaSR's `kappa = tc/(tc + Cmix
  sqrt(muEff/rho/epsilon))` from the phase's kEpsilon-family turbulence,
  written as `PaSR<rhoReactionThermo>:kappa.<phase>`). The species gain
  `alpha R(Yi)` and the energy `alpha Qdot`. As in v1912, the reaction is
  corrected after the composition and before the thermo update, so the
  chemistry sees the temperature and density of the previous thermo
  correction. `EDC` (all four versions) takes k, epsilon from the phase's
  turbulence and mu, rho from its thermo, integrates the chemistry over the
  fine-structure residence time tauStar (also with local time stepping) and
  writes `EDC<rhoReactionThermo>:kappa.<phase>`.
- **Population balance** (`type populationBalanceTwoPhaseSystem`, the
  bubbleColumnPolydisperse tutorial): a phase with `diameterModel
  velocityGroup` carries size groups `f<i>.<phase>.<balance>` of volume
  `x_i = formFactor d_i^3` (the patch types of `f.<phase>.<balance>`,
  inletOutlet on the mixture flux, each group's own value; a start-time
  file of a group is read). After the phase fractions (every outer
  corrector, or the final one with `solveOnFinalIterOnly`) `nCorr` sweeps
  of the group equations run with the phase's continuity and the birth and
  death rates of the v1912 submodels (`sourceUpdateInterval`,
  `renormalize`, `renormalizeAtRestart` honoured): coalescence
  `CoulaloglouTavlarides`, `constant`, `hydrodynamic`, `Luo`,
  `PrinceBlanch` (turbulence and buoyancy) and `LehrMilliesMewes`; breakup
  `exponential`, `powerLaw` and `LaakkonenAlopaeusAittamaa` with
  `uniformBinary` or `LaakkonenAlopaeusAittamaa` daughters; binary breakup
  `LuoSvendsen`, `LehrMilliesMewes` and `powerLawUniformBinary`; drift
  `densityChange` and `constant`; `constant` nucleation (the last two fed
  by the phase's fvOptions mass source). The phase diameter `d.<phase>`
  is the Sauter mean `1/sum(f_i/d_i)`. In reactingMultiphaseEulerFoam
  (`type populationBalanceMultiphaseSystem`) several phases can be velocity
  groups of the one balance: the groups move between them by coalescence,
  breakup and drift, the transferred mass `pDmdt.<pair>` (every phase
  pair, written) enters the pressure equation and the momentum and energy
  equations (`dmdt21 U2 - Sp(dmdt21, U1)`, `dmdt21 he2 - Sp(dmdt21, he1) +
  dmdt21 (K2 - K1)`), and the mixture fields `alpha.<balance>`,
  `d.<balance>` and `U.<balance>` are written. faceMomentum works with
  several velocity groups too (the UfEqn mass transfer takes the same
  pairs).
- **Thermal phase change with a population balance**
  (`type thermalPhaseChangePopulationBalanceTwoPhaseSystem` or
  `...MultiphaseSystem`): the thermal phase change as
  above, with the `phaseChange` drift (the listed `(a and b)` pairs'
  interfacial `iDmdt`, `+iDmdt/(rho W)` for the pair's phase1 and `-` for
  phase2, `W = sum f max(alpha, SMALL)/d` (or `/x` with `numberWeighted`),
  times `x_i/d_i` unless number weighted) and the `wallBoiling`
  nucleation (each face of the continuous phase's
  `alphatWallBoilingWallFunction` walls with `dmdt > SMALL` adds
  `gamma(i, formFactor dDep^3) dmdt/rho/x_i` to its cell). With several
  velocity groups the pairs between them carry the population balance's
  `pDmdt`: it comes first in each phase's `dmdts()` (pressure equation),
  and the two-resistance energy equations treat those pairs as pairs
  without a heat transfer model (`dmdt21 he2`, `dmdt12 he1`, in phase-pair
  order with the phase change pairs).
- **Interface-composition phase change**
  (`type interfaceCompositionPhaseChangeTwoPhaseSystem`, or
  `interfaceCompositionPhaseChangeMultiphaseSystem` with any number of
  phases, one interface temperature per pair): the `saturated`
  interface composition (`ArdenBuck`, `Antoine`, `AntoineExtended` or
  `constant` vapour pressure, `Yf = W_i/W pSat(Tf)/p`) and the `Henry`
  dissolution (`Yf = k Y_other rho_other/rho`, one `k` per specie, no
  latent-heat derivative), `Raoult` (`Yf = Y_other Yf_specie`, a
  `saturated` model per specie in a subdictionary named after it; v1912
  builds those only when both phases are const/eConst or hConst/rhoConst)
  and `nonRandomTwoLiquid` (two species, `Yf_i = Y_other,i Yf_i gamma_i`
  with the activity coefficients of the phase's mole fractions, `alpha_ij =
  alpha + Tf beta`, `tau_ij` the `lnPSat(Tf)` of each specie's
  `interaction` saturation model; gamma is 1 until the first interface
  temperature step and is updated after each) on the side of a
  multi-component phase, `spherical` and `Frossling` mass transfer
  coefficients (`massTransfer.<phase>` tables, the `massTransfer` blending)
  and the two-resistance heat transfer of thermal phase change. Species
  cross at `rho K D (Yf - Y)` (D = alphah/rho/Le of the specie), implicitly
  in the phase and explicitly out of the other phase's equation of the same
  specie; `Tf` takes `nInterfaceCorrectors` Newton steps on the interface
  energy balance with the latent heat `Ha_specie - Ha_other` at `Tf`. The
  resulting `dmdt` enters the momentum, energy and pressure equations as in
  thermal phase change; `Tf.<pair>` is written.
- **Face momentum** (`PIMPLE { faceMomentum yes; }`, as the steamInjection
  tutorial runs): the phase momentum equations without their time
  derivatives (virtual mass as `Vm (UgradU_i - (UgradU_j & U_j))`, the
  phase-change momentum transfer), the face coefficients
  `rAUf_i = 1/(alphaRho0_i/dt + interpolate(A_i) + Kdf + Vmf/dt)` with
  the face drag and virtual mass (`max(interpolate(alpha_d), residualAlpha)
  interpolate(Ki)` and `interpolate(alpha_d) interpolate(Cvm rho_c)`,
  blended on the faces), the explicit virtual-mass flux from the phases'
  old fluxes and `DUDtf`, and the drag-coupled phase fluxes `phir` after
  the pressure solution; the velocities are reconstructed from the phase
  fluxes. Lift and wall lubrication enter as `interpolate(alpha_d)
  flux(Fi)` face forces (wall-damped lift with `interpolate(limiter)`),
  turbulent dispersion as `rAUf interpolate(D) snGrad(alpha)|Sf|`, the
  phase pressure as `rAUf_i interpolate(pPrime_i) snGrad(alpha_i)|Sf|`.
- **Granular phases** (the fluidisedBed tutorials): RAS `phasePressure` and
  `kineticTheory` particle phases and the `Ergun`, `WenYu` and
  `GidaspowErgunWenYu` drags, as in twoPhaseEulerFoam cases. The phase
  pressure enters each phase's flux as
  `interpolate(rAU_i pPrime_i) snGrad(alpha_i)|Sf|` (in the reacting order:
  lift, wall lubrication, phase pressure, turbulent dispersion).
  `implicitPhasePressure` is read from each phase's fraction solver
  dictionary and applies when both phases have it: the fraction equation
  then diffuses with `DByAf_1 + DByAf_2` (each phase's `rAU pPrime` face
  coefficient, plus the dispersion's of the stored pair's first phase).
- **MRF** zones (`constant/MRFProperties`) with `faceMomentum no`: each
  phase's `MRF.DDt(alpha rho, U)`, the virtual mass's
  `MRF.DDt(Vm, U - U_other)` (`DUDt` itself has no frame term), the
  absolute old and other-phase fluxes in the ddt and drag corrections, and
  the relative mixture flux in the pressure equation. With
  `faceMomentum yes`: `MRF.DDt(alpha rho, U)` in each phase's face
  momentum equation, `MRF.DDt(U)` in the virtual mass's `UgradU` terms,
  the absolute old fluxes in the predicted and virtual-mass fluxes, the
  absolute other-phase fluxes in the drag fluxes, the relative mixture
  flux, and velocities reconstructed from the absolute phase fluxes.
- As in v1912, a phase's substantive derivative `DUDt` and kinetic energy
  `K` are first evaluated when the virtual mass or the energy equation asks
  for them, after the momentum matrices updated the velocity conditions
  (an `interstitialInletVelocity` inlet then holds the solved fraction),
  and refreshed after every pressure solution.
- **fvOptions** of type `scalarSemiImplicitSource` and
  `vectorSemiImplicitSource` (the steamInjection tutorial's injection), on
  `U.<phase>`, the phase energy, species `Yi` and, for mass,
  `thermo:rho.<phase>`. As in v1912, a mass source enters the continuity
  error (`-(fvOptions(alpha, rho) & rho)`, so the momentum and energy
  `SuSp(-contErr)` terms; with faceMomentum the `UfEqn`'s
  `SuSp(-continuityErrorSources)`) and each phase's compressibility part of
  the pressure equation (`pEqnComp -= (fvOptions(alpha, rho) & rho)/rho`,
  before the interfacial mass transfer), and through it `dgdt`; the
  phase-fraction equation itself takes no source. This holds in
  reactingMultiphaseEulerFoam cases too.

Implemented: pure phases (`purePhaseModel`) with `heRhoThermo` and
`sensibleInternalEnergy` or `sensibleEnthalpy`, laminar (Stokes) phases, constant and isothermal
diameters, SchillerNaumann and segregated drag, constantCoefficient virtual
mass, RanzMarshall heat transfer, linear or no blending, constant surface
tension and aspect ratio entries, `nEnergyCorrectors`, adjustable time
steps, lift, wall lubrication and turbulent dispersion, the Ergun, WenYu
and GidaspowErgunWenYu drags, and the phase turbulence models RAS
`kEpsilon`, `kOmegaSST`, `kOmegaSSTSato`, `mixtureKEpsilon`, `LaheyKEpsilon`,
`continuousGasKEpsilon`, `phasePressure` and `kineticTheory` and LES `Smagorinsky`,
`SmagorinskyZhang`, `kEqn`, `continuousGasKEqn` and `NicenoKEqn`, thermal phase change, multi-component
phases (gas or const/eConst liquid) and saturated, Henry, Raoult and
nonRandomTwoLiquid interface-composition phase change. `CrankNicolson` time stepping works
for compressible phases (laminar, no faceMomentum or IATE; single- or
multi-component, with or without thermal or interface-composition phase
change; reactingMultiphaseEulerFoam below too), as v1912 runs it: every ddt
term of the phase models (continuity error, momentum, energy, kinetic
energy, pressure work, species), the pressure equation's compressibility
and `dpdt` keeps a `ddt0` field advanced at every use; `dpdt` is first
evaluated at the set-up, and after a restart the first phase's lazy `DUDt`
sees its `ddt0(U)` advanced by its own momentum matrix first. The species
equations' residual-alpha pair `fvc::ddt(residualAlpha*rho, Yi) -
fvm::ddt(residualAlpha*rho, Yi)` shares one `ddt0` field, advanced by the
fvm term first (the temporary density's old levels are itself). `CrankNicolson` is refused with
reacting phases, population balances, stationary phases,
`phaseTransfer`, `transonic`, `partialElimination`, coupled patches and decomposed runs. Refused:
other phase systems, per-specie models of Raoult and nonRandomTwoLiquid
other than `saturated`, other phase models, IATE in N-phase cases,
`phaseTransfer` models other than `deposition`, the generic `alphatPhaseChangeWallFunction`, and everything
`twoPhaseEulerFoam` cases refuse.

`tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh <build-dir>`
runs OpenFOAM v1912 `reactingTwoPhaseEulerFoam` and `vela -strict` on the
laminar bubbleColumn tutorial (1875 cells), linear solvers at 1e-13:

| case | settings | t | largest difference |
|---|---|---|---|
| bubbleColumn | tutorial (3 outer correctors, 2 alpha sub-cycles) | 0.1 | L2 ~6e-6 |
| bubbleColumnLinear | as bubbleColumn, linear convection of e, K and the pressure work | 0.1 | ~1e-8 |
| bubbleColumnAdjustable | as bubbleColumnLinear, maxCo 0.1; identical deltaT sequence | 0.1 | ~1e-9 |
| bubbleColumnNoBlending | as bubbleColumnLinear, blending none (water continuous) | 0.02 | ~8e-11 |
| bubbleColumnLift | as bubbleColumnLinear, constantCoefficient lift, Antal wall lubrication | 0.02 | ~7e-9 |
| bubbleColumnLiftSwapped | bubbleColumnLift with `(water and air)` in surfaceTension (lift sign flips) | 0.02 | ~5e-9 |
| bubbleColumnTomiyama | Tomiyama lift, Frank and Tomiyama wall lubrication, sine-damped LegendreMagnaudet lift | 0.02 | ~7e-9 |
| bubbleColumnWallDamped | cosine-damped Moraga and linearly damped constant lift | 0.02 | ~5e-9 |
| bubbleColumnDragA..E | the other drag models, the Tomiyama swarm correction and aspect ratios (interfacial_variant.py; D: TomiyamaKataokaZunSakaguchi / Beetstra, E: Gibilaro / Tenneti; F: Lamb virtual mass, spherical and constantNu heat transfer, hyperbolic blending), Tomiyama lift in A and B | 0.02 | ~1e-8 |
| bubbleColumnRAS | RAS tutorial (mixtureKEpsilon), linear convection | 0.02 | ~1e-8 |
| bubbleColumnKEpsilon | as bubbleColumnRAS with kEpsilon in both phases, initial air fraction within [0.01, 0.99] | 0.02 | ~5e-8 |
| bubbleColumnLES | LES tutorial (NicenoKEqn water, continuousGasKEqn air), linear convection | 0.02 | ~7e-9 |
| bubbleColumnSmagorinsky | as bubbleColumnLES with SmagorinskyZhang and Smagorinsky | 0.02 | ~2e-8 |
| bubbleColumnKOmegaSST | as bubbleColumnKEpsilon with kOmegaSST in both phases | 0.01 | ~5e-10 |
| bubbleColumnKOmegaSSTSato | as bubbleColumnKOmegaSST with kOmegaSSTSato in the water | 0.01 | ~1e-9 |
| bubbleColumnLahey | as bubbleColumnKEpsilon with LaheyKEpsilon (water) and continuousGasKEpsilon (air), air fraction within [0.01, 0.75], PBiCGStab for k, epsilon and e, 1 ms steps | 0.004 | ~8e-9 |
| bubbleColumnKEqn | as bubbleColumnLES with kEqn (water) and Smagorinsky (air), fractions within [0.01, 0.99] | 0.01 | ~5e-10 |
| bubbleColumnDispersion | bubbleColumnRAS with Gosman (water in air) and Burns (air in water) turbulent dispersion | 0.02 | ~8e-9 |
| bubbleColumnDispersionSwapped | bubbleColumnRAS with LopezDeBertodano and constantCoefficient dispersion, pairs named `(water and air)` | 0.02 | ~7e-9 |
| bubbleColumnCN | as bubbleColumnLinear with `CrankNicolson 0.5` (0.9 is unstable in OpenFOAM itself; gate 1e-6: v1912's own U moves by 2e-8 in the second step when the p_rgh tolerance changes) | 0.1 | ~5e-8 |
| bubbleColumnEnthalpy | as bubbleColumnLinear with hRefConst sensible-enthalpy air (dpdt) and eRefConst water | 0.05 | ~7e-9 |
| bubbleColumnIATE | laminar bubbleColumnIATE tutorial (IATE air diameter, wake entrainment), fixed 5 ms steps, linear kappai convection | 0.05 | ~6e-9 |
| bubbleColumnMRF | as bubbleColumnLinear with an MRF rotor zone (2 rad/s) across the water column, 6 steps of 1e-3 s (rotation amplifies round-off: v1912's own velocities move by 2e-7 within two tutorial steps when the p_rgh tolerance changes) | 0.006 | L2 ~1e-7 |
| bubbleColumnMRFFace | the same with faceMomentum yes | 0.006 | L2 ~1e-10 |
| steamInjection | thermal phase change: the steamInjection tutorial without its injection source, faceMomentum no, upwind convection, a seeded steam cloud and temperatures around Tsat, 30 steps | 0.03 | ~4e-10 |
| steamInjectionFace | as steamInjection with faceMomentum yes, as the tutorial ships | 0.03 | ~3e-9 |
| steamInjectionTransonic(Face) | as steamInjection(Face) with transonic yes (div(phid.*,p_rgh) upwind, PBiCGStab p_rgh) | 0.03 | <1e-7 |
| steamInjectionSource | as steamInjection with the tutorial's fvOptions injection (steam mass, energy and the commented-out momentum source) from t = 0 | 0.03 | ~3e-10 |
| steamInjectionSourceFace | as steamInjectionSource with faceMomentum yes | 0.03 | ~3e-9 |
| steamInjectionTableFile | as steamInjection with the tutorial's setTimeStep function object (a tableFile deltaT) and adjustTimeStep yes | 0.02025 | ~1e-12 |
| bubbleColumnLiftSwappedFace, bubbleColumnWallDampedFace, bubbleColumnDispersionSwappedFace | those cases with faceMomentum yes | 0.02 | ~2e-9 |
| fluidisedBed | laminar fluidisedBed tutorial (phasePressure particles, implicit phase pressure, GidaspowErgunWenYu drag, virtual mass), faceMomentum no, linear energy convection, 5 steps | 0.001 | ~6e-10 |
| fluidisedBedFace | as fluidisedBed with faceMomentum yes, as the tutorial ships | 0.001 | ~1e-10 |
| fluidisedBedRAS | RAS fluidisedBed tutorial (kineticTheory particles, kEpsilon air), faceMomentum no, linear energy convection, 5 steps; held to 1e-6 (the friction stress amplifies round-off: v1912's own frictional viscosity moves by 7e-8 when the p_rgh tolerance changes) | 0.001 | ~2e-7 |
| fluidisedBedRASHrenyaSinclair | fluidisedBedRAS with HrenyaSinclair, LunSavage and JohnsonJacksonSchaeffer | 0.001 | ~1e-7 |
| fluidisedBedRASFace | as fluidisedBedRAS with faceMomentum yes, as the tutorial ships | 0.001 | ~9e-8 |
| LBend | the RAS LBend tutorial (Syamlal, SyamlalRogersOBrien, CarnahanStarling, Schaeffer; Johnson-Jackson walls; faceMomentum), 5 steps from the empty bend; OpenFOAM run with a zero-filling operator new (v1912's partialSlip leaves refValue uninitialised) | 0.0005 | ~2e-10 |
| LBendSeeded | solids 0.1-0.3 and Theta seeded (tests/multiphase/lbend_seed.py), wall2 elastic (restitution 1), 4 steps of 1e-5 s | 4e-5 | ~1e-12 |
| LBendSeededPU | as LBendSeeded with faceMomentum no, 3 steps | 3e-5 | ~1e-12 |
| LBendFriction | solids 0.2-0.51 (Schaeffer friction acts), 3 steps of 1e-6 s | 3e-6 | ~3e-9 |
| bubbleColumnSpecies | the bubbleColumnEvaporating tutorial as a basicTwoPhaseSystem (air/H2O gas, Ranz-Marshall heat transfer), upwind, a seeded vapour fraction and temperatures around 350 K, 4 steps (the flow is chaotic beyond: v1912's own result moves by 2e-6 at step 8 from a 16th-digit change) | 0.01 | ~9e-10 |
| bubbleColumnEvaporating | the bubbleColumnEvaporating tutorial (saturated H2O, Arden Buck, spherical/Frossling mass transfer) with the same seeding, 12 steps | 0.03 | ~1e-9 |
| bubbleColumnSpeciesCN, bubbleColumnEvaporatingCN | bubbleColumnSpecies and bubbleColumnEvaporating with `CrankNicolson 0.2` (0.5 makes OpenFOAM's species case diverge in its third step) | 0.01, 0.03 | ~2e-9, ~7e-10 |
| steamInjectionCN, steamInjectionSourceCN | steamInjection and steamInjectionSource with `CrankNicolson 0.2` | 0.03 | ~7e-10 |
| bubbleColumnEvaporatingReacting | the RAS tutorial (reactingPhaseModel gas, reversible water-gas shift with fractional orders, EulerImplicit, PaSR, kEpsilon gas, water evaporation), upwind, 10 steps | 0.01 | ~5e-10 |
| bubbleColumnEvaporatingReactingLaminar | the same with the laminar combustion model, 5 steps | 0.005 | ~1e-10 |
| bubbleColumnEvaporatingReactingEDC2005, ...EDC2016 | the same with EDC v2005 / v2016, 5 steps | 0.005 | ~1e-10 |
| bubbleColumnPolydisperse | the RAS tutorial (22 air size groups, CoulaloglouTavlarides, exponential/uniformBinary breakup, densityChange drift, mixtureKEpsilon), linear convection and multivariate upwind groups, 10 steps of 1e-3 s | 0.01 | ~5e-10 |
| bubbleColumnPolydisperseRenorm | the same solving two sweeps every outer corrector, sources every second sweep, renormalized groups, 6 steps | 0.006 | ~5e-10 |
| bubbleColumnPolydisperseFace | the same with faceMomentum yes, 5 steps | 0.005 | ~5e-10 |
| bubbleColumnPolydisperseModels | constant, hydrodynamic, Luo, PrinceBlanch and LehrMilliesMewes coalescence, powerLaw and LaakkonenAlopaeusAittamaa breakup (both daughter distributions), 5 steps | 0.005 | ~1e-9 |
| bubbleColumnPolydisperseBinary | LuoSvendsen, LehrMilliesMewes and powerLawUniformBinary binary breakup, 5 steps | 0.005 | ~1.5e-9 |
| bubbleColumnPolydisperseDrift | constant and densityChange drift, constant nucleation from a point air mass source (air fraction held at 0.01 or more), 5 steps | 0.005 | ~2e-10 |
| bubbleColumnEvaporatingDissolving | the tutorial as it ships (multi-component const/eConst/perfectFluid liquid, saturated water vapour, Henry air dissolution), upwind, 20 steps; the dissolved air compared times alpha.liquid | 0.05 | ~4e-9 |
| bubbleColumnRaoult | the same with both phases rhoConst and Raoult (saturated Antoine air) instead of Henry | 0.05 | ~6e-9 |
| bubbleColumnNRTL | the same with a trace specie N2 in both phases and nonRandomTwoLiquid (water and N2) instead of the saturated water on the gas side | 0.05 | ~6e-9 |
| wallBoiling | the RAS wallBoiling tutorial (mapped inlet, faceMomentum, LaheyKEpsilon water, continuousGasKEpsilon steam, Burns dispersion, Jayatilleke and wall-boiling alphat walls, fixedMultiPhaseHeatFlux) with its second-stage heat flux q = 1e5 from t = 0, steam seeded to 0.01, linear convection, fixed 40 energy sweeps, 50 steps | 0.005 | ~2e-9 |
| wallBoiling1D | the 1D tutorial likewise (both walls heated, q = 5e5, laminar steam, kEpsilon water, phaseFraction partitioning) | 0.005 | ~1e-12 |
| wallBoiling1DLinearTsub | wallBoiling1D with the steam's linearTsub diameter | 0.005 | ~1e-13 |
| wallBoiling1DKI | wallBoiling1D with the KocamustafaogullariIshii departure diameter (surface tension 0.07 N/m added) | 0.005 | ~1e-13 |
| wallBoiling1DPolynomialTsat | wallBoiling1D with a polynomial saturation temperature | 0.005 | ~1e-15 |
| wallBoiling1DPolydisperse | wallBoiling1D with the steam a velocityGroup of 10 size groups (phaseChange drift, wallBoiling nucleation; `tests/multiphase/wallboiling_polydisperse.py`) | 0.005 | ~5e-13 |
| wallBoiling1DPolydisperseNW | the same with the drift number weighted | 0.005 | ~5e-13 |
| wallBoilingIATE | the wallBoilingIATE tutorial likewise (IATE steam diameter with all five sources, linear kappai convection), 20 steps (at this fixed step the run itself goes unstable after 0.0024 s in both codes) | 0.002 | ~6e-9 |
| wallBoilingKOmegaSST | wallBoiling with kOmegaSST in both phases (mapped omega inlet), 20 steps; the steam's k moves by ~6e-8 in the two inlet corner cells | 0.002 | ~6e-7 (gate 1e-6) |

The numbers are the largest difference of `alpha.air`, `p_rgh`, `p`,
`U.air`, `U.water`, `T.air`, `T.water`, `phi.air` and `phi.water` relative
to their largest values (the turbulence cases add `k`, `nut`, `alphat`
and, for k-epsilon, `epsilon` of both phases and the mixture `km` and
`epsilonm`; steamInjection compares the steam and water fields plus
`iDmdt.steamAndWater` and `Tf.steamAndWater`, the bubbleColumnEvaporating
cases the gas and liquid fields plus `H2O.gas`, `air.gas` and
`Tf.gasAndLiquid`); the gates are 1e-7 at every written time and 1e-5
in the L2 norm for the tutorial case, whose uniform initial energy makes
`limitedLinear` follow the last bit of each value. Without blending the flow
amplifies round-off quickly (OpenFOAM's own velocities move by 2e-3 at
t = 0.05 when the water density changes by one unit in the last place), so
that case stops at 0.02. Each comparison has a must-fail control (water
density +0.1%), and a determinism gate requires identical bytes from two
runs and different bytes after a one-ULP density change.

## reactingMultiphaseEulerFoam cases

A case whose `system/controlDict` names `application reactingMultiphaseEulerFoam;`
and whose `constant/phaseProperties` names `type basicMultiphaseSystem;`
(or `thermalPhaseChangeMultiphaseSystem;`) runs the same solver with OpenFOAM v1912 reactingMultiphaseEulerFoam's
algorithm. It shares the blending, momentum and energy steps of
[reactingTwoPhaseEulerFoam cases](#reactingtwophaseeulerfoam-cases) and
differs in these places:

- **Fractions**: every phase fraction is read from its own file and
  transported (MULES per phase with the relative flux of the other phases,
  `limitSum` on the limited corrections, then the fractions are scaled to
  sum to one and clipped). As in v1912, alpha sub-cycling resets the old
  fractions, so each outer corrector advects from the previous one's
  result.
- **Pressure**: no partial elimination by default; the drag enters
  explicitly through the momentum equations' drag, each phase's
  compressibility term enters the pressure equation separately, and the
  velocities are reconstructed from each phase's own flux.
- **Courant number** from the largest of the phase and mixture fluxes.
- `prghTotalPressure` outlets (`p0`, `U`, `phi`, `rho`).
- **Any number of phases** (`phases (a b c ...)`). Drag, virtual mass and
  heat transfer are read per ordered pair (`(a in b)`; drag also
  `segregated` on `(a and b)`), each pair blended by its own blending
  entry (`linear` with per-phase `minFully/minPartlyContinuousAlpha`, or
  `none`). Every pair's drag and virtual mass act on both phases; each
  phase's heat transfer sums over its pairs. `limitSum` balances the
  limited corrections of all phases.
- **Surface tension** (`constant` sigma) for every pair with an
  `interfaceCompression` entry, from the curvature of the pair's interface,
  in each phase's buoyancy flux.
- **Interface compression**: for pairs with `cAlpha` > 0 the relative flux
  gains `min(cAlpha phic, max(phic)) nHatf`, phic = (|phi| + |phir|)/|Sf|.
- **Lift and wall lubrication** per ordered pair, with the models and the
  v1912 pair orientation of reactingTwoPhaseEulerFoam cases above.
- **MRF** (`constant/MRFProperties`): the rotating-frame acceleration in
  the momentum and virtual-mass terms, relative fluxes in the pressure
  equation and rotating wall velocities, as v1912.
- `pressureWorkAlphaLimit` in a phase's `thermophysicalProperties` filters
  its pressure work as v1912 does; drag, swarm correction and aspect
  ratio models as in reactingTwoPhaseEulerFoam cases.

- Phase turbulence: v1912's N-phase library has only the generic models,
  RAS `kEpsilon` and `kOmegaSST` and LES `Smagorinsky` and `kEqn`, each on
  its phase's fraction, density and flux, corrected after the final
  outer corrector's pressure solution as in the two-phase solver.
- Turbulent dispersion (`constantCoefficient`, `LopezDeBertodano`, `Burns`,
  `Gosman`, blended with the `turbulentDispersion` or default method) per
  pair: with the pair's stored first phase s1, `phiF_s1 +=
  interpolate(rAU_s1 D) snGrad(alpha_s1)|Sf|` and the other phase gets the
  opposite with its own `rAU`, as v1912's MomentumTransferPhaseSystem.
- **Face momentum** (`PIMPLE { faceMomentum yes; }`, pUf): as in
  reactingTwoPhaseEulerFoam cases, per pair. Each pair's face drag and
  virtual mass enter the face coefficient of both its phases
  (`rAUf_i = 1/(byDt(alphaRho0f_i) + interpolate(A_i) + AFf_i)`, AFf_i the
  sum over the phase's pairs, each phase its own, unlike the two-phase
  solver), the explicit virtual-mass, lift (wall-damped too), wall
  lubrication and turbulent dispersion fluxes are face fluxes, the drag
  fluxes use each pair's face drag and the other phase's absolute flux,
  and the velocities are reconstructed from the phase fluxes. MRF zones
  work as with faceMomentum no.
- **Thermal phase change** (`type thermalPhaseChangeMultiphaseSystem`): as
  in reactingTwoPhaseEulerFoam cases, for every pair named in the
  `heatTransfer.<phase>` tables (each pair `<phase1>And<Phase2>` keeps its
  own interface temperature, interfacial and wall mass transfer), with one
  saturation model for the system. Wall boiling
  (`alphatWallBoilingWallFunction`) adds each wall's mass transfer to the
  pair of the liquid and the wall's `otherPhase`, so different walls can
  boil into different vapour phases.

`CrankNicolson` works here as in reactingTwoPhaseEulerFoam cases (not with
MRF zones). Two v1912 details matter with several phases: each virtual-mass
pair adds its own `fvm::ddt(U)`, so a phase in k pairs advances
`ddt0(U.<phase>)` k times in its momentum equation (each pair's term sees
the value after its own advance), and the sub-cycled time stores every
phase fraction's old levels again at each alpha sub-cycle and at the clip
after them, so the old-old level is the result of sub-cycle n - 1. After a
restart, a phase's first `DUDt` follows the `fvm::ddt(U)` terms that come
before it in the pair order.

- **Partial elimination** (`PIMPLE { partialElimination yes; }`): the
  explicit drag goes into the mixture flux only, and after the pressure
  corrector the coupled drag system (`1` on the diagonal, `-rAU_i K` off
  it; on the faces its interpolate, or `-rAUf_i Kf` with faceMomentum) is
  solved for the velocities and fluxes in v1912's order (LU without
  pivoting). Up to eight phases.
- **Stationary phases** (`type pureStationaryIsothermalPhaseModel`): a
  fixed phase such as a packed bed. Its velocity, fluxes, kinetic energy
  and continuity error are zero (U and phi are neither read nor written)
  and it has no momentum or energy equation. The moving phases' fractions
  are limited by the void fraction `1 - sum alpha_stationary` (MULES and
  `limitSum` with the stationary corrections held fixed, then scaled to
  the void fraction), and the mixture density and velocity average the
  moving phases only. v1912 cannot start such a case as shipped (an
  `orientedType` check aborts in `phaseSystem::calcPhi`), so the gate runs
  OpenFOAM with that flag-only check disabled. The anisothermal
  `pureStationaryPhaseModel` is refused: v1912's energy equation reads its
  velocity through a reference to a destroyed temporary. With
  faceMomentum the stationary phase has no face momentum equation (its
  `rAUf` and `phiHbyA` are zero); a virtual mass model between a
  stationary and a moving phase is refused there, because v1912 aborts on
  it (it reads the stationary phase's unset `UgradU` matrix).

Refused in this mode: `phaseTransfer` models other than `deposition`, the two-phase turbulence models (mixtureKEpsilon,
continuousGasKEqn, NicenoKEqn, SmagorinskyZhang, phasePressure,
kineticTheory), and everything
reactingTwoPhaseEulerFoam cases refuse except MRF.

`tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh <build-dir>`
runs OpenFOAM v1912 `reactingMultiphaseEulerFoam` and `vela -strict` on the
laminar bubbleColumn tutorial (to t = 0.1), a three-phase variant of it,
the four-phase MRF mixerVessel2D tutorial and the RAS wall-boiling
tutorials, linear solvers at 1e-13:

| case | settings | largest difference |
|---|---|---|
| bubbleColumn | tutorial (3 outer correctors, 2 alpha sub-cycles) | L2 ~4e-5 |
| bubbleColumnLinear | linear convection of e, K and the pressure work | ~1e-7 |
| bubbleColumnAdjustable | as bubbleColumnLinear, maxCo 0.1 | ~1e-7 |
| bubbleColumnOneCycle | as bubbleColumnLinear, one alpha sub-cycle | ~2e-9 |
| bubbleColumnSource | as bubbleColumnOneCycle with fvOptions mass, momentum and energy point sources of the air | ~2e-8 |
| bubbleColumnKEpsilon | as bubbleColumnOneCycle with kEpsilon in both phases, fractions within [0.01, 0.99], six steps of 1e-3 s | ~2e-9 |
| bubbleColumnKOmegaSST | the same with kOmegaSST | ~2e-9 |
| bubbleColumnLES | the same with kEqn (water) and Smagorinsky (air) | ~2e-9 |
| bubbleColumnDispersion | bubbleColumnKEpsilon with Burns (air in water) and LopezDeBertodano (water in air) turbulent dispersion | ~1.4e-9 |
| bubbleColumnDispersionGosman | bubbleColumnKEpsilon with Gosman (air in water) and constantCoefficient (water in air) | ~8e-10 |
| column3Phase | bubbleColumnLinear plus an oil phase (all six pairs, surface tension), 0.02 s | ~1e-7 |
| column3PhaseStationary(PE) | column3Phase with the oil stationary (pureStationaryIsothermalPhaseModel), and with partialElimination | ~3e-8 |
| column3PhaseStationary(PE)Face | the same with faceMomentum (air-water virtual mass only), 10 steps of 1e-3 s | ~5e-11 |
| column3PhaseTransonic(Face) | column3Phase with transonic yes (div(phid.*,p_rgh) upwind, PBiCGStab p_rgh), 0.02 s; Face: faceMomentum, ten steps of 1e-3 s | ~6e-8 |
| column3PhaseLift | column3Phase with lift and wall lubrication on every pair, 0.02 s | ~8e-8 |
| column3PhaseAttou | column3Phase with AttouFerschneider drag on four ordered pairs (all three pair forms), 0.02 s | ~7e-9 |
| bubbleColumnDragA, B, D, F | the two-phase column with the interfacial_variant.py variants, 0.02 s (F 0.01 s: OpenFOAM's own velocities move 2e-6 with a tighter p_rgh tolerance by 0.02 s) | ~1e-8 |
| column3PhaseCompression | column3Phase with cAlpha 0.5 (air/water) and 1 (water/oil), 0.01 s | ~2e-7 |
| column3PhaseMRF | column3Phase with an MRF zone in the column, 0.06 s | ~6e-8 |
| bubbleColumnCN | as bubbleColumnLinear with `CrankNicolson 0.5` (L2 gate 5e-6: OpenFOAM against itself with a tighter p_rgh tolerance differs by 8e-7 in L2) | L2 ~1e-6 |
| bubbleColumnCNOneCycle | as bubbleColumnCN with one alpha sub-cycle | ~2e-8 |
| column3PhaseCN | column3Phase with `CrankNicolson 0.5`, 0.02 s | ~3e-9 |
| bubbleColumnLinearFace, column3PhaseFace, column3PhaseLiftFace, column3PhaseMRFFace | the same with faceMomentum yes, ten steps of 1e-3 s (at 5e-3 s steps a tighter p_rgh tolerance moves OpenFOAM's own velocities by 1e-7 within three steps) | 0.01 | ~2e-10 |
| bubbleColumnLinearFace, column3PhaseFace, column3PhaseLiftFace, column3PhaseMRFFace, column3PhaseAttouFace | the same with faceMomentum yes, ten steps of 1e-3 s (at 5e-3 s steps a tighter p_rgh tolerance moves OpenFOAM's own velocities by 1e-7 within three steps) | 0.01 | ~2e-10 |
| mixerVessel2D | tutorial, 3 steps of 1e-5 s, `VELA_EMULATE_V1912_ALIASING=1` | ~2e-8 |
| wallBoiling1D_2phase | the tutorial with both walls heated from t = 0 (q = 5e5), vapour seeded at 0.01, every phase at the saturation temperature, linear convection, 40 steps of 1e-4 s | ~5e-9 |
| wallBoiling1D_2phaseLinearTsub | the same with the steam's linearTsub diameter | ~1e-11 |
| wallBoiling1D_2phaseKI | the same with the KocamustafaogullariIshii departure diameter | ~1e-10 |
| wallBoiling1D_2phasePolydisperse | the same with a population balance of the steam (phaseChange drift, wallBoiling nucleation); the interface temperature's last-bit round-off grows with the boiling start | ~1e-7 (gate 3e-7) |
| wallBoiling1D_3phasePolydisperse | wallBoiling1D_3phase with gas and gas2 as two velocity groups of one population balance (pDmdt between them), 3 steps; the same round-off grows ~30x per step | ~1e-7 (gate 3e-7) |
| wallBoiling1D_3phase | the same with two vapour phases, each wall boiling into its own one (two phase-change pairs) | ~7e-10 |

The sub-cycled cases are gated at 5e-7 (1e-4 in L2 for the tutorial,
whose limitedLinear energy follows the last bit; the +0.1% density control
differs by ~9e-4) because v1912's repeated alpha re-advection amplifies
round-off; with one sub-cycle the gate is 1e-7. In column3Phase OpenFOAM's
own result grows a one-ulp change ~16x per step after 0.02 s, so it is
gated there at 3e-7 (column3PhaseLift too); with compression the growth
starts earlier, so column3PhaseCompression stops at 0.01 s with a 1e-6
gate. The wall-boiling tutorials start subcooled (368 K), which condenses
the seeded vapour away within a few cells and drives OpenFOAM's own vapour
temperature negative, so the gates start at saturation; after 4 ms the
wall boiling switches on along the wall and that switch amplifies
round-off, so they stop there. The Debian v1912 build blows up on mixerVessel2D
within a few steps through its odd-cell `fvc::reconstruct` defect (see
[multiphaseEulerFoam cases](#multiphaseeulerfoam-cases)); Vela emulates it
there, and a control run without the emulation must differ. Each
comparison has a must-fail control and a determinism gate, as above.

## multiphaseEulerFoam cases

A case whose `system/controlDict` names `application multiphaseEulerFoam;`
runs any number of incompressible, isothermal phases, each with its own
velocity (`src/solvers/multiphase_euler.cpp`), as OpenFOAM v1912's
`multiphaseEulerFoam` (the solver configured in
`constant/transportProperties`; later OpenFOAM versions replaced it) does
on a static mesh:

- **Phases.** `phases ( <name> { rho; nu; kappa; Cp; diameterModel; } ...
  )`; the diameter is `constant` d or `isothermal` d0 (p0/p)^(1/3).
  `kappa` and `Cp` are read and unused, as in OpenFOAM v1912 (its energy
  equations are never solved). The phases are laminar. Fields:
  `alpha.<phase>`, `U.<phase>`, `p_rgh` and, when present, `phi.<phase>`;
  `p`, `alphas`, the mixture `U`, `phi` and `rho` are computed and written.
- **Phase fractions** by explicit MULES of every phase on the mixture flux
  and the relative fluxes `phi_i - phi_j` (`div(phi,alpha.*)` and
  `div(phir,alpha.*,alpha.*)` schemes), with interface compression where
  `interfaceCompression` asks for it and alpha sub-cycles
  (`nAlphaSubCycles`); the limited corrections are made to sum to zero
  over the phases (`limitSum`). With sub-cycles and several outer
  correctors, each later corrector starts from the previous one's
  fractions (OpenFOAM stores alpha's old level at every sub-cycle time
  index), except in the run's first step, where the first sub-cycle keeps
  the step's starting fractions as the old level.
- **Momentum.** One matrix per phase (no momentum predictor) with the
  viscous stress, virtual mass (`virtualMass ( (a b) Cvm ... )`, against
  the other phases' substantive derivatives) and, in the pressure
  corrector, the drag of every other phase explicit in each phase's flux
  and velocity.
- **Pressure.** `p_rgh` from the phase-fraction-weighted fluxes, with
  surface tension (`sigmas`) and the contact angles of
  `alphaContactAngle` walls, as `CorrectPhi` once at the start on the
  mixture flux; `fixedFluxPressure`, `totalPressure` and
  `fluxCorrectedVelocity` outlets.
- **Drag**, per pair: `SchillerNaumann`, `Ergun`, `Gibilaro`,
  `GidaspowErgunWenYu`, `GidaspowSchillerNaumann`, `SyamlalOBrien`,
  `WenYu`, `interface` (no drag) and `blended` (the models of a in b and b
  in a weighted by the phase fractions), each with `residualPhaseFraction`
  and `residualSlip`. OpenFOAM keeps the pair tables in hash tables and
  looks the virtual-mass and drag entries up in their iteration order;
  VelaCFD follows the same order, so a case whose pair list could be read
  two ways is resolved as OpenFOAM resolves it.
- **Rotating frames** (`constant/MRFProperties`): the Coriolis term
  `alpha (1 + Cvm/rho) Omega x U` in each momentum matrix and
  `Omega x U` in the substantive derivative, rotating walls, and the phase
  fluxes made absolute for the pressure corrector and relative again
  phase by phase, so that, as in OpenFOAM, the drag of a phase sees the
  absolute flux of the phases after it and the relative flux of those
  before it.
- **Field relaxation of `p_rgh`** (`relaxationFactors { fields { p_rgh
  ...; } }`, `p_rghFinal` on the final outer corrector): after the phase
  fluxes, against `p_rgh` at the corrector's start; `p` and the phase
  velocities take the relaxed pressure (the velocities its matrix flux).
- **Time step** from `maxCo` on the mixture flux (`maxAlphaCo` is not read,
  as in OpenFOAM v1912).
- **Crank-Nicolson** (`ddtSchemes { default CrankNicolson <psi>; }`):
  `fvm::ddt(alpha,U)`, the virtual mass's `fvm::ddt(U)`, `DDtU`'s
  `fvc::ddt(U)` and the flux correction `ddtCorr(U,phi)` each keep their
  off-centred derivative as v1912 does: created at the first use (step 1,
  coefficient 1) and advanced at every use after it, so `ddt0(U.<phase>)`
  is advanced twice per step (momentum and DDtU) and the flux correction's
  once per pressure corrector. The alpha sub-cycle leaves v1912's
  phase-fraction old-old level at the old level (two sub-cycles) or at the
  result of sub-cycle n - 2, and Vela does the same. Restarts read and write
  the scheme's files (see [io.md](io.md)).

Refused: phase turbulence, other diameter models, nested `blended` drag,
a `p_rghFinal` relaxation factor without a `p_rgh` one (OpenFOAM stops),
ddt schemes other than Euler and CrankNicolson (CrankNicolson not with MRF
zones, coupled patches or decomposed runs), fvOptions, coupled patches other
than `cyclic` and `cyclicAMI` (gate cases `bubbleColumnCyclic`,
`bubbleColumnAMI`; decomposed runs work too).

`tests/multiphase/multiphase_euler_openfoam_validation.sh <build-dir>`
runs OpenFOAM v1912 `multiphaseEulerFoam` and `vela -strict` on its
tutorials, with `p_rgh`, `p_rghFinal` and `pcorr` converged to 1e-17 (at
1e-13 the light air drifts by 1e-9 in a few steps):

| case | settings | t | largest difference |
|---|---|---|---|
| bubbleColumn | tutorial (air into water, blended drag, virtual mass) | 0.25 | L2 ~2e-7 |
| bubbleColumnLinear | as bubbleColumn, linear momentum convection | 0.25 | ~5e-11 |
| bubbleColumnCN | as bubbleColumnLinear with `CrankNicolson 0.9` | 0.25 | ~7e-10 |
| bubbleColumnRelax | as bubbleColumnOuter with p_rgh relaxation 0.9 | 0.05 | ~4e-12 |
| bubbleColumnMRF | as bubbleColumnLinear with an MRF zone (omega 2 rad/s) on a box in the column | 0.25 | ~4e-11 |
| damBreak4phase | water, oil, mercury and air: surface tension, compression, contact angles, adjustable deltaT, totalPressure and fluxCorrectedVelocity outlets | 0.05 | ~4e-8 |
| damBreak4phaseCN | damBreak4phase with `CrankNicolson 0.9` (three alpha sub-cycles, changing deltaT) | 0.02 | ~1.4e-10 |
| mixerVessel2D | four phases stirred by a rotor in an MRF zone (rotating blade walls), with the reconstruct defect emulated (below) | 2 steps | ~6e-13 |

The numbers are the largest difference of every phase's `alpha`, `U` and
`phi`, `p_rgh` and `p` relative to their largest values; the time steps
must be identical. The tutorial bubbleColumn uses `limitedLinearV`, whose
limiter follows the last bits of the velocity differences: OpenFOAM's own
velocities move by 3e-7 when the water density changes by one unit in the
last place, so that case is held to 1e-6 in the L2 norm; the others to
1e-7 and 1e-6 at every written time. Must-fail controls raise the water
density by 0.1%, and each must fail. A determinism gate runs bubbleColumn
twice with binary output and requires identical bytes, and a one-ULP
change of that density must change them.

The Debian OpenFOAM v1912 build computes `fvc::reconstruct` with the
defective tensor-vector product described in
[solvers.md](solvers.md#nonnewtonianicofoam) (in every odd cell the y
component reads the new x). On Cartesian meshes the tensor is diagonal and
nothing changes; on mixerVessel2D's mesh the phase velocities of the first
step get spurious y components of 1e3 m/s, which the virtual mass then
amplifies until OpenFOAM stops with a floating-point exception: the
tutorial does not run in that build. The mixerVessel2D gate therefore runs
VelaCFD with `VELA_EMULATE_V1912_ALIASING=1` (validation only) for the two
steps OpenFOAM completes, and checks that the exact product, VelaCFD's
default, gives a different result.

`tests/solvers/test_multiphase_euler.cpp` collapses a water column over a
layer of oil in a closed air-filled box (bounded fractions summing to one,
volumes kept, the column spreads, determinism) and checks that an unknown
drag model is refused.

## potentialFreeSurfaceFoam cases

A case whose `system/controlDict` names `application
potentialFreeSurfaceFoam;` runs a single incompressible phase with a
linearised free surface (`src/solvers/potential_free_surface.cpp`), as
OpenFOAM's `potentialFreeSurfaceFoam` (v1912) does on a static mesh. It is
pimpleFoam (laminar, RAS or LES; MRF and fvOptions; `PIMPLE` controls) on
the pressure `p_gh = p - g.C`:

- **Fields.** `p` (kinematic) and `p_gh` are both read. At start-up `p_gh`
  is set to `p - g.C`, the boundary as OpenFOAM's assignment leaves it
  (fixed-value conditions keep their values; zero-gradient faces take
  `p_b - g.Cf` until they are next evaluated). `p = p_gh + g.C` is written
  with the solution. `constant/g` is read (`hRef` is not used). The wave
  height `zeta` (a vector field, `0/zeta` read if present) is written too:
  zero inside, the surface height on the `waveSurfacePressure` patches.
- **`waveSurfacePressure`** on `p_gh` (keywords `phi`, `zeta`, `rho`): the
  surface height on the patch moves with the face flux, `zeta = zeta0 + dt
  n phi/|Sf|` (Euler and CrankNicolson; backward uses the two old levels,
  following the ddt scheme of `zeta`), and the patch value is `-g.zeta`. It
  is updated whenever `p_gh`'s equation is assembled, so each pressure
  corrector sees the flux of the one before, and `zeta0` is the height at
  the end of the previous time step.
- The free surface itself usually takes `pressureInletOutletParSlipVelocity`
  for U, and moving bodies `fixedNormalInletOutletVelocity` (see
  numerics.md).

`application potentialFreeSurfaceDyMFoam;` runs the same equations on a
moving mesh (`constant/dynamicMeshDict` with `dynamicMotionSolverFvMesh`;
the Laplacian and solid-body motion solvers of pimpleFoam, see
solvers.md). As OpenFOAM v1912's solver:

- `rAU` (1/A of the last pressure corrector) is a field: read from the
  start time if present (1 otherwise) and written. CorrectPhi runs once at
  start-up and after every move with `rAUf = interpolate(rAU)`, and the
  flux correction always uses the face velocity `Uf` (`ddtCorr(U, Uf)`,
  `Uf` written and read back on a restart).
- `p = p_gh + g.C` uses the moved cell and face centres.
- The point conditions of the tutorial are supported: `fixedNormalSlip`
  (the point moves in the plane normal to `n`) and `oscillatingDisplacement`
  (`amplitude sin(omega t)`), and `inverseDistance` takes OpenFOAM's sized
  patch list (`inverseDistance 1(floatingObjectBottom)`). The cell
  displacement keeps the `fixedNormalSlip` type, written with a zero
  `fixedValue` entry as OpenFOAM does.
- A static mesh (no motion solver) is refused: use potentialFreeSurfaceFoam.

Two v1912 details matter for exact agreement: `zeta`'s old time level is
created at its first update and stored again at the second update of the
first time step (the field's time index is only set by that store), so in
the first step every update after the first adds to the first update's
height; and setting the `fixedFluxPressure` gradients (constrainPressure)
updates no other `p_gh` condition, so the other patch values stay as the
last solve (or the start-up assignment) left them until `p_gh` is solved.

`tests/multiphase/potential_free_surface_dym_openfoam_validation.sh
<build-dir>` runs OpenFOAM v1912 `potentialFreeSurfaceDyMFoam` and `vela
-strict` on its oscillatingBox tutorial (the moving box bottom) with the
linear solvers converged to round-off, comparing p, U, phi, Uf, rAU,
pointDisplacement, the moved points and zeta to 1e-9: the tutorial's PISO
for 50 steps, a PIMPLE variant (momentum predictor, 2 outer correctors),
the tutorial's maxCo 0.4 time-step control with its function objects to
0.1 s, and a restart from OpenFOAM's 0.025. They agree to ~1e-11 or better.

`tests/multiphase/potential_free_surface_openfoam_validation.sh
<build-dir>` runs OpenFOAM v1912 `potentialFreeSurfaceFoam` and `vela
-strict` on the oscillatingBox tutorial mesh (blockMesh, topoSet,
subsetMesh; 3829 cells) and compares p, U, phi and the free-surface zeta:

| case | settings | steps | largest difference |
|---|---|---|---|
| oscillatingBox | PISO, 2 correctors, ramp 0.05 s, PCG 1e-15 | 50 | 3e-15 (U, phi) |
| oscillatingBoxPimple | momentum predictor, 2 outer correctors | 30 | 3e-15 |
| oscillatingBoxBackward | backward ddt (U and zeta) | 30 | 6e-14 (zeta) |
| oscillatingBoxTangential | `fixTangentialInflow yes`, the box also moving sideways | 30 | 3e-14 (zeta) |
| oscillatingBoxRAS | kEpsilon with wall functions | 30 | 3e-14 (nut) |
| oscillatingBoxTutorial | the tutorial's GAMG (converged), maxCo 0.4, 10 s ramp, forces and faceZone surfaceFieldValue | 0.5 s | 2e-12 (U) |

The time-step sequences are identical, and the tutorial's function-object
outputs agree to 4e-16. With the tutorial's vertical motion the box's side
faces carry round-off fluxes (about 1e-26) whose sign decides inflow under
`fixTangentialInflow yes`, so that variant also moves the box sideways. Each
comparison is repeated with the box amplitude raised by 0.1% in the VelaCFD
copy and must fail, and a determinism gate requires identical bytes from two
runs (and different bytes after a one-ULP amplitude change).


## cavitatingFoam cases

A case whose `system/controlDict` names `application cavitatingFoam;` runs
OpenFOAM's (v1912) homogeneous equilibrium cavitation model
(`src/solvers/cavitating.cpp`): one mixture of liquid and vapour whose
density follows the pressure through a barotropic compressibility, with
the vapour fraction taken from the density.

- **Files.** `constant/thermodynamicProperties` (`psil`, `rholSat`, `psiv`,
  `pSat`, `rhoMin` and `barotropicCompressibilityModel` `linear`, `Chung`
  or `Wallis`), `constant/transportProperties` (two Newtonian phases, the
  vapour first in `phases`), `0/rho`, `0/alpha.<vapour>`, `p`, `U` and the
  turbulence fields. `rho` and `alpha.<vapour>` are written with the
  solution.
- **Equations**, each PIMPLE iteration: rho from `ddt(rho) + div(phi, rho)
  = 0` (clipped at `rhoMin`), the vapour fraction `alphav = (rho -
  rholSat)/(rhovSat - rholSat)` limited to [0, 1] and the compressibility
  `psi` from it, the momentum equation `ddt(rho, U) + div(rhoPhi, U)`, then
  the pressure equation `ddt(psi, p) - (rhol0 + (psil - psiv) pSat)
  ddt(alphav) - pSat ddt(psi) + div(phi, rho) + div(phiGradp) -
  laplacian(rho rAU, p)`. After each pressure solution rho, alphav and psi
  follow the new pressure, and the pressure is corrected back from rho.
  With a single outer corrector the pressure is first set from rho.
- **Viscosity.** The mixture viscosity is computed once from the start
  vapour fraction and never updated (OpenFOAM's solver never corrects the
  mixture), and the turbulence model is the incompressible one on the
  volumetric flux (laminar, RAS or LES).
- **Time step.** `adjustTimeStep` limits both the flow Courant number
  (`maxCo`) and the acoustic Courant number (`maxAcousticCo`, required in
  `controlDict`, from `1/sqrt(psi)`), as OpenFOAM's.
- LTS, fvOptions and ddt schemes other than Euler are refused; moving
  meshes run as `cavitatingDyMFoam` (below).

Two v1912 details matter for exact agreement: the pressure's old level is
created by the first pressure equation of a run, so in the first step it is
the pressure after the first corrector's assignment from rho; and the Chung
and Wallis models (unlike linear) do not create psi's old level in their
constructors, so in the first step it is psi after the first vapour-fraction
update.

`tests/multiphase/cavitating_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `cavitatingFoam` and `vela -strict` on the throttle tutorial
mesh (blockMesh and three refinement passes, 28k cells) with a vapour
cavity seeded behind the throat and the linear solvers converged to
round-off, comparing U, p, rho, phi, alpha.vapour and the turbulence fields
to 1e-9: kOmegaSST with each compressibility model, 2 outer correctors, the
tutorial's maxCo/maxAcousticCo time-step control, a restart from
OpenFOAM's own output and the LES tutorial (kEqn). They agree to ~3e-13.
The tutorials' limited convection schemes are replaced by linear for rho
and U: on the uniform start fields they flip on round-off in OpenFOAM
itself. Each comparison is repeated with pSat raised by 0.1% in the VelaCFD
copy and must fail, and a determinism gate requires identical bytes from two
runs (and different bytes after a one-ULP pSat change).

## interMixingFoam cases

A case whose `system/controlDict` names `application interMixingFoam;` runs
OpenFOAM's (v1912) three-phase VOF solver (`src/solvers/inter_mixing.cpp`):
three incompressible fluids, the first (alpha1, e.g. air) immiscible with the
other two, and phases 2 and 3 miscible through a diffusivity.

- **Files.** `constant/transportProperties` with `phases (<1> <2> <3>)`, one
  Newtonian sub-dictionary per phase (`nu`, `rho`), `sigma12`, `sigma13` and
  `D23`; `0/alpha.<1>`, `0/alpha.<2>`, `0/alpha.<3>` (all three are read;
  alpha3 is reset to `1 - alpha1 - alpha2` at the start, its patches keep
  their types), `p_rgh`, `U` and the turbulence fields.
- **Fractions.** alpha1 is advected with MULES using the interface
  compression flux of alpha2 and alpha3 (`cAlpha`), the bounded explicit
  limiter (bounds 0 and 1) and a diagonal update; the phase-2 flux is limited
  the same way, diffuses into phase 3 with `D23` (only where phase 3 is
  present), and alpha2 is then solved implicitly with its diffusion term.
  `nAlphaSubCycles`, `nAlphaCorr` and `cAlpha` come from the `alpha.<1>`
  solver entry, and `alpha.<2>` is solved with its own configured solver.
- **Mixture.** rho and mu are the fraction-weighted sums (unbounded
  fractions), nu = mu/rho. The surface tension coefficient blends `sigma12` and
  `sigma13` by the clipped fractions of phases 2 and 3; the curvature uses the
  `grad(alpha.<1>)` scheme.
- **Turbulence**: laminar, RAS or LES on the mixture (incompressible models).
- LTS, ddt schemes other than Euler, fvOptions and contact-angle conditions
  are refused.

`tests/multiphase/inter_mixing_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `interMixingFoam` and `vela -strict` on the damBreak tutorial
(blockMesh, setFields) with the linear solvers converged to round-off and
compares U, p_rgh, p, phi, the three fractions and the turbulence fields to
1e-9: the tutorial with surface tension for one step, without surface tension
with the adjustable time step to 0.03 s, sub-cycles off with 2 alpha and 2
outer correctors, strong diffusion with 3 sub-cycles, kEpsilon and a restart
from OpenFOAM's own output. They agree to ~2e-10. Surface tension is only
compared over one step: next to the interface, in cells of phase 1, alpha3 is
a few units in the last place of 1 and the sigma blend follows it, so from
the second step OpenFOAM itself moves by 4e-7 when the pressure tolerance
changes. Each comparison is repeated with rho of phase 2 raised by 0.1% in the
VelaCFD copy and must fail, and a determinism gate requires identical bytes
from two runs (and different bytes after a one-ULP change of rho).

## interIsoFoam cases

A case whose `system/controlDict` names `application interIsoFoam;` runs
OpenFOAM's (v1912) geometric VOF solver (`src/solvers/inter_iso.cpp`,
`src/fv/iso_advection.cpp`): interFoam's mixture, momentum and p_rgh
equations, with the phase fraction moved by the isoAdvector method instead of
MULES.

- **Advection.** alpha is interpolated to the mesh points (inverse distance);
  in each interface cell (`surfCellTol` < alpha < 1 - `surfCellTol`) the
  isovalue whose isosurface cuts the cell into the right fluid volume is
  found to `isoFaceTol`; the isoface moves with the velocity interpolated to
  its centre (cellPoint), and the fluid volume through each downwind face is
  the time integral of its submerged area over the step. Other faces take the
  upwind volume. Cells that over- or undershoot pass the surplus on through
  their downwind faces (`nAlphaBounds` passes), then alpha is snapped
  (`snapTol`) and clipped (`clip`). rhoPhi = (rho1 - rho2) dVf/dt + rho2 phi.
- **Controls** (fvSolution `alpha.<phase1>`): `nAlphaSubCycles` (required),
  `cAlpha` (required, unused, as in OpenFOAM), `isoFaceTol` and
  `surfCellTol` (1e-8), `nAlphaBounds` (3), `snapTol` (0), `clip` (true).
  `frozenFlow` in PIMPLE skips the flow solution (prescribed velocity).
- **Outer correctors.** With `nOuterCorrectors` > 1, alpha is advected again
  from the step start in every corrector with the mean of the step-start and
  latest U and phi, as OpenFOAM's.
- **Moving meshes** (`constant/dynamicMeshDict`, the motion solvers of
  pimpleFoam/interFoam): the mesh moves at the first outer corrector (every
  one with `moveMeshOuterCorrectors`), then gh, ghf and, with `correctPhi`
  (on by default), the corrected absolute flux of Uf made relative, as
  interFoam. The advection uses U relative to the mesh motion (U minus the
  reconstructed mesh flux, on the cells and on the patches that take
  arithmetic updates; fixed-value, mixed and slip patches keep their
  values), scales alpha by Vsc0/Vsc after the isosurface fluxes (the old and
  new cell volumes, interpolated within sub-cycles) and divides the face
  volumes by Vsc. The run starts with interFoam's initial CorrectPhi (rAUf =
  1, or the stored rAU with `correctPhi`, written as `rAU`).
- **Adaptive refinement** (`dynamicRefineFvMesh`): as interFoam's (the
  solver is rebuilt on each refined mesh with the mapped fields; with
  `correctPhi` the flux of the mapped Uf is corrected).
- **Cyclic patches** (translational `cyclic`): the upwind start of the face
  volumes takes the neighbour cell across the patch, and the interpolated
  point values add both sides of the patch, as OpenFOAM's (no isoface flux
  crosses a cyclic in v1912 either).
- **Decomposed runs** (`-parallel`): the face volumes of processor faces are
  computed by the side whose cell sends the flow out and copied (negated)
  to the other side after the isosurface fluxes and after each bounding
  pass, and the bounds and statistics are global, as OpenFOAM v1912's.
- **`gradAlphaNormal yes`**: the interface normals come from
  `grad(alpha.<phase>)` (its gradSchemes entry, patch values corrected as
  OpenFOAM's gaussGrad), normalised in the cells, interpolated to the
  points, normalised there and averaged back to each cell with weights
  1/|x_point - C|; a surface cell's point values are then the signed
  distances of its points from the plane through its centre, and the
  isosurface is cut from those. Refused with symmetry, symmetryPlane and
  wedge patches (OpenFOAM constrains the point normals there).
- **Time schemes.** Momentum and the `ddtCorr` flux correction take Euler or
  Crank-Nicolson (`CrankNicolson <psi>`, as in interFoam cases; the
  standingWave tutorial uses 0.5 and agrees with v1912 to 1e-9 at 0.3 s on
  its adjustable time step). The isoAdvector has no ddt scheme of its own.
- **Not yet:** `writeIsoFaces` / `writeSurfCells` / `writeBoundedCells`,
  other coupled patches (cyclicAMI, rotational cyclics), LTS and backward
  are refused. The
  advection runs on the host (the interface cells are few and irregular); the
  flow solution stays on the device.

`tests/multiphase/inter_iso_openfoam_validation.sh <build-dir>` runs
OpenFOAM v1912 `interIsoFoam` and `vela -strict` with the linear solvers
converged to round-off and compares U, p_rgh, p, phi and alpha (and k,
epsilon, nut) to 1e-9: the damBreak tutorial to 0.15 s, with 3 sub-cycles,
with 2 outer correctors and the momentum predictor, without snapping and
clipping, with kEpsilon, and restarted from OpenFOAM's own output; the
frozen-flow discInConstantFlow tutorial to 4 s; and a sphere carried by a
uniform flow through a 3-D box whose interior points are moved at random
(non-planar faces); the sloshingTank2D tutorial (solid-body SDA motion) to
0.5 s; and damBreakSqueezed, the damBreak tank whose right wall moves in
(displacementLaplacian, correctPhi, 3 sub-cycles) to 0.05 s; and the
damBreakWithObstacle tutorial (adaptive refinement, serial) for 25 steps of
0.001 s; and the discInConstantFlowCyclicBCs tutorial (cyclic patches,
frozen flow) to 10 s; with `gradAlphaNormal`, damBreak to 0.1 s, the
skewed sphere for 3 steps and the cyclic disc started at a corner (it
crosses both cyclic pairs) to 1 s (compared to 1e-7: a one-ULP change of U
moves OpenFOAM's own alpha by 8e-9 there); and the three setFlow
tutorials: discInReversedVortexFlow (vortex2D, refined mesh) to 1 s,
notchedDiscInSolidBodyRotation (rotation, reversed at 0.1 s) to 0.2 s and
sphereInReversedVortexFlow (vortex3D, 24^3 cells) to 0.1 s, where U and phi
are identical (OpenFOAM's own alpha moves 1e-4 by 0.25 s on the sphere when
the flow scale changes by one ULP). They agree to
1e-10 or better, with identical time steps, except damBreakSqueezed (1e-8,
compared to 1e-7): in its first step the flux through the atmosphere is
round-off, so the inflow switch of pressureInletOutletVelocity at the top
left corner face follows the round-off, as in interFoam's damBreakStretched.
The damBreak cases stop before the splash on the right wall, which amplifies
round-off in OpenFOAM itself, and the skewed case stops after 4 steps: the
isoAdvector is discontinuous in alpha, and there one ULP of U moves single
cells of OpenFOAM's own alpha by 1e-5 at the fifth step. Each comparison is
repeated with rho of water (frozen flow: the velocity) raised by 0.1% in the
VelaCFD copy and must fail, and a determinism gate requires identical bytes
from two runs (and different bytes after a one-ULP change of rho).
`tests/parallel/parallel_validation.sh` runs the damBreak tutorial with
interIsoFoam to 0.1 s on 4 (2 2 1) processors and with `gradAlphaNormal`
on 3 (1 3 1) processors against
OpenFOAM v1912 `interIsoFoam -parallel` (agreement ~1e-12) and against
VelaCFD's serial run.

Cyclics split between processors (`processorCyclic` patches) work as in
OpenFOAM v1912: the isoface volume through a processorCyclic face is
computed by the side the interface leaves and sent to the other side, as
on processor faces (an in-processor cyclic is not synchronised, so
OpenFOAM's own serial and decomposed runs of such a case differ, by 0.3 in
alpha in discInConstantFlowCyclicBCs), and the point values of alpha and U
add the other side's values across each processorCyclic patch after the
collocated copies are summed, as v1912's volPointInterpolation (a point on
two processorCyclic patches adds both; then every copy takes the value of
its copy on the lowest processor). The parallel gate case `discCyclicIso`
(discInConstantFlowCyclicBCs to 1.9 s, hierarchical (2 2 1) split, the
disc crossing the split cyclic) agrees with `interIsoFoam -parallel` to
1e-13.

### OpenFOAM v2412 interIsoFoam (`reconstructionScheme`)

An `alpha.<phase>` solver dictionary with `reconstructionScheme` is the
OpenFOAM v2412 dialect (its geometricVoF library); v1912 has no such key.
The solver is then v2412's interIsoFoam: the same flow equations, with
v2412's isoAdvection (surface cells whose cut fails are skipped, a zero
flux counts as downwind, its cut tolerances and its conservative bounding
of over- and undershoots in one pass over the surface cells and their face
neighbours). The reconstruction schemes:

- **`isoAlpha`**: the isosurface of the point-interpolated alpha, as v1912.
- **`gradAlpha`**: a PLIC plane normal to the least-squares gradient of
  alpha over the cells (and boundary faces) sharing a point with the cell.
- **`plicRDF`**: PLIC planes whose normals are iterated (`iterations`, 5;
  stop when the mean normal change is below `tol`, 1e-6, or its normalised
  form below `relTol`, 0.1, from the second iteration) as the least-squares
  gradient of the reconstructed distance function RDF: in each interface
  cell the signed distance of its centre to its own plane, in the cells
  sharing a point with an interface cell the distance to the neighbouring
  planes weighted by the squared cosine of the angle between each plane
  normal and the direction to its centre (boundary faces likewise; a cell
  with no neighbouring plane keeps its last value). The first guess is the
  last step's planes seen from C - U dt, weighted by the inverse in-plane
  distance (`interpolateNormal`, on by default), or grad(alpha) where those
  normals spread more than ~11 degrees; cells whose mean angle to their
  neighbours' normals exceeds 15 degrees keep their plane from the previous
  iteration. The planes persist between steps; `RDF` is written at every
  write time, as v2412.

`writeFields true` writes `interfaceNormal.<phase>` (the area vector of each
cut cell's isoface or plane, pointing into the fluid) and
`interfaceCentre.<phase>` of the last reconstruction.

**Porosity** (v2412 interIsoFoam, `constant/porosityProperties` with
`porosityEnabled true`; the key in the alpha dictionary is overridden by
it, as v2412): the field `0/porosity` (pore fraction, in (0, 1]) is read
and written with the results, and the JensenEtAl2014 model
(`JensenEtAl2014Coeffs`: `alpha`, `beta`, `d50`, `KC`, `gamma_p`) adds to
the momentum equation an implicit Darcy-Forchheimer drag
alpha (1-n)^2 mu/(n^2 d50^2) + rho |U| beta (1 + 7.5/KC) (1-n)/(n^2 d50),
with mu the mixture viscosity of the limited alpha, and the added mass
gamma_p (1-n) ddt(rho, U); the equation is then divided by the porosity n
(rows of the matrix, its source and its boundary coefficients). The
isoAdvection divides the isoface speed by n and advects and bounds alpha
over the pore volume n V; the mass flux is divided by the linearly
interpolated porosity, and the phase fraction and both Courant numbers use
the pore volume. Porosity needs an Euler `ddt(rho,U)` and no MRF zones
(refused otherwise). compressibleInterIsoFoam refuses `porosityEnabled`
(v2412 stops there too, as it creates no porosity field).

On decomposed meshes (`-parallel`) the zoneCPC stencil of each cell also
holds the cells and boundary faces of the other processors that share a
point with it, the cells next to the interface are marked across
processors, the plicRDF residuals are summed over all processors and the
flux bounding passes its corrections across the processor faces, as
v2412's zoneDistribute and isoAdvection do; a plicRDF disc crossing the
corner of four processors agrees with v2412's own 4-processor run to
1e-15. Not yet in the v2412 dialect: cyclic patches on decomposed meshes,
and plicRDF on contact-angle walls (refused).
The v2412 tutorials damBreak, iobasin, notchedDiscInSolidBodyRotation,
standingWave, weirOverflow, discInConstantFlow, waveExampleStreamFunction
and porousDamBreak (verificationAndValidation) agree with v2412 after one
step (discInConstantFlow to 1e-14 over 150 steps; porousDamBreak to 1e-10,
its solver tolerances).
`tests/multiphase/inter_iso_v2412_validation.sh <build-dir>` compares five
generated 2-D cases (a sloshing layer with a drop under each scheme, the
isoAlpha one again with a porosity falling from 1 to 0.4 across the box,
and a plicRDF disc carried out through the walls) with stored v2412
results to 1e-8 (they agree to ~1e-12); its must-fail controls change the
water viscosity by 1%, limit plicRDF to one iteration and change gamma_p
by 1%.

## icoReactingMultiphaseInterFoam cases

A case whose `system/controlDict` names `application icoReactingMultiphaseInterFoam;`
runs OpenFOAM's (v1912) N-phase VOF solver with heat and mass transfer
(`src/solvers/ico_reacting_multiphase_inter.cpp`): incompressible phases that
share one temperature, each with its own thermophysical model, species in
multi-component phases, Lee phase change and melting solids.

- **Phase system** (`constant/phaseProperties`, `type
  massTransferMultiphaseSystem`): phases of type `pureMovingPhaseModel`,
  `pureStaticPhaseModel`, `pureStaticSolidPhaseModel` (heSolidThermo) and
  `multiComponentMovingPhaseModel`, each read from
  `thermophysicalProperties.<phase>` (rhoConst, incompressiblePerfectGas,
  icoPolynomial or Boussinesq; hConst or hPolynomial; const or polynomial
  transport). Phases are taken in OpenFOAM's hash-table order, which fixes
  the order of every sum. `surfaceTension` (constant) per pair,
  `interfacePorous` (VollerPrakash) and `massTransferModel` (Lee, on the
  temperature, optionally naming the specie it feeds).
- **Phase fractions.** Every phase is moved by MULES with the pair-wise
  compression of `cAlphas`, the mass-transfer sources and `nAlphaSubCycles`
  and `nAlphaCorr`; static phases are carried by the mixture flux too.
  Species of multi-component phases are carried as volume fractions with
  `cYi`, then converted to mass fractions.
- **Momentum, pressure, energy.** rho is solved from continuity; the
  momentum equation gets the interface porosity, the p_rgh equation the
  volume sources of the mass transfer, and the temperature equation (in
  rhoCp form) the latent heat of the Lee models. The time step also obeys
  `maxAlphaDdt` and `maxDi` (diffusion number of static phases).
- **Turbulence:** laminar, kEpsilon (RAS), Smagorinsky and kEqn (LES), the
  models OpenFOAM v1912 builds for this solver.
- **Closed domains:** when no boundary fixes `p_rgh`, the level is set with
  `pRefCell`/`pRefPoint` and `pRefValue` (PIMPLE), as in interFoam cases.
- **Moving meshes:** `constant/dynamicMeshDict` with a motion solver (for
  example solidBody rotation with cyclicAMI between the rotor and the
  stator) moves the mesh once per time step, after the phase fractions and
  before the PIMPLE loop (or in every outer iteration with
  `moveMeshOuterCorrectors`); `correctPhi` rebuilds the flux from `Uf`.
- **Not yet:** other mass transfer models, more than one model per specie,
  `nYiSubCycles` > 1, fvOptions, LTS and ddt schemes other than Euler are
  refused. Decomposed runs (`-parallel`) match OpenFOAM v1912's decomposed
  runs.

### OpenFOAM v2412 cases

A case written by OpenFOAM v2412 (its banner) follows v2412's solver, which
differs from v1912's:

- the alpha sub-cycles (`nAlphaSubCycles`) repeat the whole phase-system
  solve (compression fluxes, mass-transfer sources, limiter, implicit
  predictor and MULES correction) on a part of the time step each, and the
  mixture mass flux is their time average; v1912 sub-cycles only the
  explicit MULES step;
- the PIMPLE loop has no continuity solve (rho is the mixture density of
  the new phase fractions) and solves species and temperature before the
  momentum equation, which sees the phase properties of the new
  temperature;
- the latent heat of the mass-transfer models goes in implicitly (`Sp`/`Su`
  of each model, with the latent heat of the direction of the net transfer)
  and the pressure equation gets the volume change only when every model
  has `includeVolChange` on;
- `kineticGasEvaporation` (Hertz-Knudsen, with the interface area from the
  cells cut by the `isoAlpha` iso-surface of the point-interpolated phase
  fraction; serial runs);
- `interfaceOxideRate` (oxideFormation): `mDot = C Salpha Soxide ST`,
  `Salpha` 1 in those cut cells, `Soxide = max((oxideCrit - alpha_to)/oxideCrit, 0)`,
  `ST = exp(1 - 1/max((T - Tsolidus)/(Tliquidus - Tsolidus), 1e-6))`, plus
  `rho_to source()` in the cells next to `timeVaryingMassSorption` patches
  of the oxide fraction (that condition steps its value explicitly from the
  old-time value; inside the alpha sub-cycle each sub-step counts as a time
  step, as in v2412);
- `diffusionGasEvaporation` (poolEvaporationMultiComponent): `mDot =
  -pos(T - Tactivate) C rho_gas D_v (grad(Ygm) . nVolHatfv) area/(1 - YvSat)`,
  `Ygm = max(alpha_from YvSat + alpha_to Y_v, 0)`, YvSat from an Antoine
  `saturationPressure` (other types refused), `D_v = alphah/rho/Le`. Neither
  it nor interfaceOxideRate has a linearisation: their dmdt goes into the T
  equation explicitly;
- a multi-component phase's `addDiffusion true` (with `Sct`, default 1)
  adds v2412's turbulent diffusion step `fvm::ddt(Y) - fvc::ddt(Y) -
  laplacian(alpha nut/Sct, Y)` (solver `diffusion<Y field>`) after the
  species MULES solve;
- tabulated thermo (`icoTabulated` density, `hTabulated` heat capacity,
  `tabulated` viscosity and conductivity, on non-uniform temperature tables
  of up to 8 rows);
- the point values next to a cyclicAMI also take the contributions from the
  other side of it (also for every point interpolation of a v2412 case).

`tests/multiphase/ico_reacting_v2412_validation.sh <build-dir>` builds a
four-phase rotating mixer (the mesh of the v1912 mixerVesselAMI2D tutorial)
with evaporation, surface tension, tabulated phases and 3 alpha sub-cycles,
and compares 3 time steps with results stored from OpenFOAM v2412 (they
agree to 1e-10); a changed evaporation coefficient and a single sub-cycle
must fail. The v2412 mixerVesselAMI2D and solidMelting2D tutorials match
v2412 to 1e-10 too; poolEvaporation needs externalWallHeatFluxTemperature,
which this solver refuses.
`tests/multiphase/ico_phase_change_v2412_validation.sh <build-dir>` compares
four 2-D cases (oxide with a sorption wall and alpha sub-cycling, kinetic
with and without the volume change, diffusion with kEpsilon and
addDiffusion) with stored v2412 results within 1e-8; kabs, C and the
Antoine A raised, or addDiffusion off, must fail.

`tests/multiphase/ico_reacting_multiphase_openfoam_validation.sh <build-dir>`
runs OpenFOAM v1912 `icoReactingMultiphaseInterFoam` and `vela -strict` with
the linear solvers converged to round-off: the inertMultiphaseMultiComponent
tutorial (4 phases, species, surface tension) to 0.02 s, also with the
momentum predictor, with Smagorinsky LES and closed at the top (pRefCell);
the evaporationMultiComponent
tutorial (Lee evaporation into vapour.gas, kEpsilon) for 7 steps; and the
solidMelting2D tutorial (static solid, Boussinesq melt, porosity) to 2 s.
They agree to 1e-9 (melting: 5e-7) with identical time steps. The
evaporation tutorial starts from rest, so its first flux through the open
top is round-off whose sign switches the outlet conditions; OpenFOAM's own
result then moves by 1e-3 when its pressure tolerance changes. The gate
therefore uses zero-gradient top conditions with a fixed p_rgh, and starts
the two liquid rows under the surface above Tactivate so evaporation acts
from the first step. The melt convection grows OpenFOAM's own round-off
tenfold per second, so that case stops at 2 s and is compared to 1e-6. Each
comparison is repeated with the density of oil or the Lee coefficient raised
by 0.1% and must fail, and a determinism gate requires identical bytes from
two runs (and different bytes after a one-ULP change of a density). The
same script runs inert to 0.005 s on 4 processors and solidMelting2D to
0.5 s on 2 against OpenFOAM's decomposed runs (reconstructed), with the
same controls.

### cavitatingDyMFoam: moving meshes

`application cavitatingDyMFoam;` runs the same model on a moving mesh
(`dynamicMotionSolverFvMesh` with any motion solver VelaCFD supports). Each
time step moves the mesh once, before the PIMPLE loop; with `correctPhi`
(the default) the flux is rebuilt from the face velocity `Uf` and made
divergence-free by a `pcorr` Poisson equation on the mass flux (the
`pcorr` solver must be in `fvSolution`), then made relative to the mesh
motion. What v1912 does, and VelaCFD follows:

- the pressure equation's `div(phi, rho)` uses the absolute flux, and the
  flux is made relative only after its correction; `Uf` takes its normal
  part from that relative flux;
- the equation also carries a mesh-motion part, `- div(psi_f meshPhi, p -
  p1)`, evaluated with the pressure (and its boundary values) left by the
  previous corrector, where `p1` is the pressure the first time step
  started from (before its assignment from rho) and zero in later steps;
- the vapour fraction's old level is created by the first pressure
  equation of the run.

The validation script above adds `throttleDyM` (kOmegaSST, 3 correctors,
3 steps) and `throttleDyMLaminar` (2 correctors, 2 steps): the throttle
translating at (5 2 0) m/s from the liquid start, compared to 1e-9 like
the others: U, rho and the fluxes agree to ~1e-11, p to ~2e-10 (rho's
round-off divided by the liquid compressibility). Their must-fail control changes the mesh
speed by 1%. Known gap: with vapour present, the pressure next to the
cavity edges differs from v1912 (~3e-5 in the first step, growing to ~1e-2
of the pressure within a few steps, in proportion to the mesh speed);
VelaCFD reports it as an *approximated* notice. Liquid regions match.

## overInterDyMFoam cases

A case whose `system/controlDict` names `application overInterDyMFoam;`
runs interFoam on overset meshes (`src/solvers/over_inter.cpp`): the
`dynamicOversetFvMesh` setup, stencils and overset matrices of
[overPimpleDyMFoam](solvers.md#overpimpledymfoam-overset-meshes) combined
with the VOF algorithm above. What v1912 does, and VelaCFD follows:

- **After each mesh motion** (first outer corrector) the registered fields
  are interpolated at the acceptor cells: U and its old level, p_rgh, p,
  alpha and alpha2, rho, nu and the turbulence fields. alpha's old level is
  interpolated on the first time step only: afterwards OpenFOAM's
  registry visits `alpha.water_0` before `alpha.water`, whose first change
  of the step overwrites it again. `Uf` and `phi` are blended with the old
  and new face masks, `phi` is masked and made relative, and U is zero in
  hole cells.
- **The alpha equation** has the divergence source of a non-solenoidal
  flux, `divU = div(phiCN + meshPhi)`, interpolated at the acceptors (the
  overset leaves `phi` divergent next to the moving walls). The TVD
  limiter's gradient of alpha is interpolated; the interface normal's
  (`nHat`) is not. Every alpha corrector ends with alpha interpolated.
- **The momentum equation** adds `- Sp(ddt(rho) + div(rhoPhi), U)`, with
  `div(rhoPhi)` interpolated. `rAU = 1/A` and `H` are interpolated; `H` is
  kept in hole cells (its flux enters `phiHbyA` on their faces) and U is
  zeroed there instead. The buoyancy flux `phig` is zero on the faces of
  hole cells. In the velocity reconstruction the two face sums (of
  `n Sf` and `n phi`) are interpolated at the acceptors, but not the
  reconstructed velocity itself (this shows where acceptors are each
  other's donors). `Uf` is corrected with the unmasked flux; `phi` is
  masked after it, at the end of each pressure corrector.
- **The reference level** is set on `p_rgh` (`p_rgh = pRefValue` in the
  reference cell, `p = p_rgh + rho gh`), not on `p` as in interFoam.
- **Courant numbers** (also the interface Courant number) sum the masked
  face fluxes and interpolate the sums at the acceptors, so `maxCo` and
  `maxAlphaCo` time-step control picks OpenFOAM's time steps.

Refused by name: `correctPhi yes` (and a missing `correctPhi`, which
defaults to yes), `massFluxInterpolation`, `moveMeshOuterCorrectors`, the
momentum predictor, Crank-Nicolson alpha, MRF, turbulence models other than
`kEpsilon`, `oversetAdjustPhi yes` (it matches v1912 on the first time
step only), restarts from a time with a nonzero flux (v1912's initial
flux correction on the overset mesh is not reproduced yet), and the
refusals of overPimpleDyMFoam. Overset zones may move
with `solidBody` or `sixDoFRigidBodyMotion` (floatingBody); as in
OpenFOAM, a six-DoF body moves only the points that its patches reach
through the mesh, so the other zones stay put. A `solvers` list in
`dynamicMeshDict` (floatingBodyWithSpring) runs one motion solver per part,
each moving the points of its `cellSet` or `cellZone`, and the
displacements add up: `solidBody` parts and at most one
`sixDoFRigidBodyMotion` body. A body with `CofGvelocity <name>` publishes its
velocity at the end of each step, and a `solidBody` part with
`solidBodyMotionFunction drivenLinearMotion` (same `CofGvelocity`, optional
`normal` whose component is removed) moves by that velocity times the next
time step, as v1912 does. `rigidBodyMotion` moves overset zones too, with
body trees: each body moves the points its patches reach, so a child body on
its own zone (a propeller or rudder inside a hull's zone, as in the
boatAndPropeller tutorial) follows its parent's joints and then its own. The
body forces take the velocity gradient interpolated at the acceptor cells,
as v1912 does (it matters where cells next to a body wall are acceptors).
The boatAndPropeller tutorial itself (725k cells after its refinements)
is too large to gate; run as published with the linear solvers tightened,
its first two time steps agree with v1912 to about 2e-10, with identical
time steps and joint states.

`variableHeightFlowRate` (alpha on open sides, `lowerBound`, `upperBound`,
optional `phi`) is zero gradient where the flux leaves or is zero; where it
enters, the face value is fixed to the cell value clipped to 0 below
`lowerBound` and 1 above `upperBound`. As in v1912 the face value after the
MULES corrector averaging stays the one of the last coefficient update.

`tests/multiphase/over_inter_openfoam_validation.sh` runs the twoSimpleRotors
tutorial (two counter-rotating rotors, cellVolumeWeight, a water/air
interface across both rotors and the background) against v1912 with the
linear solvers tightened: laminar with the tutorial's PIMPLE loop (2 outer
and 3 pressure correctors, MULESCorr, 3 alpha correctors, 2 subcycles) and
with explicit MULES, 3 steps each, and the tutorial's kEpsilon with its
`maxCo`/`maxAlphaCo` time-step control and probes to 0.03 s (identical time
steps). alpha, p_rgh, p, U, phi, k, epsilon, nut and the probes agree to
about 1e-10 of their largest values, cell types exactly; each comparison is
repeated with one rotor turning 0.1% faster in the VelaCFD copy and must
fail. It also runs the floatingBody tutorial on a coarsened mesh (a
six-DoF box held to a vertical line, Newmark, kEpsilon, the tutorial's
PIMPLE loop and time-step control to 0.1 s): fields agree to about 2e-11,
the moved mesh points to 2e-14, with identical time steps; its control
raises the body's density by 0.1%. floatingBodyWithSpring runs the same way
(the box on a linear spring with a plane constraint, its zone carried by a
drivenLinearMotion part, variableHeightFlowRate sides, kEpsilon, to 0.1 s):
fields about 2e-11, points 5e-14, identical time steps. hullPropellerRudder
is a small boatAndPropeller-like case built by the gate (one blockMesh with
four blocks, subsetMesh cuts three bodies): a floating hull on Pz and Ry
joints with a propeller (Rx) and a rudder (Ry) as its children on nested
zones, both turned by `prescribedRotation` (table and sine omega), Newmark
with `nIter 3`, kEpsilon, to 0.05 s: fields about 7e-11, points 2e-15,
identical time steps; its control raises the hull's mass by 0.1%.
