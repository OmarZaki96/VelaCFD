# Solvers: vela, velaSimple and velaPimple

VelaCFD's incompressible solvers run OpenFOAM case directories unchanged and
follow OpenFOAM's algorithms step by step, so logs and results can be
compared directly. Everything inside the iteration loop runs on the device;
only scalar residuals and diagnostics are copied to the host.

| VelaCFD | OpenFOAM | Algorithm | fvSolution dictionary |
|---|---|---|---|
| `velaSimple` | `simpleFoam` | steady SIMPLE, SIMPLEC (`consistent yes`) | `SIMPLE` |
| `velaPimple` | `pimpleFoam`, `pisoFoam` | transient PIMPLE; PISO with `nOuterCorrectors 1` | `PIMPLE` (or `PISO`) |
| `velaInter` | `interFoam` | two-phase VOF (MULES) on `p_rgh`, PIMPLE; see [multiphase.md](multiphase.md) | `PIMPLE` |
| `vela` | `reactingFoam` | multi-species compressible flow with finite-rate chemistry (janaf/sutherland mixtures, Arrhenius / third-body / fall-off reactions, EulerImplicit and ODE solvers), PIMPLE; see [combustion.md](combustion.md) | `PIMPLE` |
| `vela` | `rhoReactingFoam` | reactingFoam with `heRhoThermo` and rhoPimpleFoam's pressure corrector; see [combustion.md](combustion.md) | `PIMPLE` |
| `vela` | `rhoReactingBuoyantFoam` | rhoReactingFoam with buoyancy (p_rgh pressure equation); see [combustion.md](combustion.md) | `PIMPLE` |
| `vela` | `XiFoam` | premixed turbulent combustion, b-Xi flame wrinkling model (`heheuPsiThermo`); see [premixed.md](premixed.md) | `PIMPLE` |
| `vela` | `XiDyMFoam` | XiFoam on a moving mesh (`dynamicMeshDict`); see [premixed.md](premixed.md#xidymfoam-moving-meshes) | `PIMPLE` |
| `vela` | `coldEngineFoam` | cold-flow engine: compressible PIMPLE on a layered piston mesh (`constant/engineGeometry`); see [engine.md](engine.md) | `PIMPLE` |
| `vela` | `sonicDyMFoam` | sonicFoam on a moving mesh (`dynamicMeshDict`); see [compressible.md](compressible.md#sonicdymfoam-moving-meshes) | `PIMPLE` |
| `vela` | `rhoCentralDyMFoam` | rhoCentralFoam on a moving mesh (`dynamicMeshDict`); see [compressible.md](compressible.md#rhocentraldymfoam-moving-meshes) | none |
| `vela` | `XiEngineFoam` | premixed combustion (b-Xi) in an engine: XiFoam on a layered piston mesh with crank-angle time; see [engine.md](engine.md) | `PIMPLE` |
| `vela` | `PDRFoam` | premixed combustion with obstacles: b-Xi with the porosity/distributed resistance (PDR) model and pressure-relief baffles; see [pdr.md](pdr.md) | `PIMPLE` |
| `vela` | `chemFoam` | single-cell chemistry at constant pressure or volume (`initialConditions`); see [chem.md](chem.md) | none |
| `vela` | `fireFoam` | buoyant fires and turbulent diffusion flames: single-step reaction (EDM, infinitelyFastChemistry), radiation, hydrostatic initialisation of `p_rgh`; see [fire.md](fire.md) | `PIMPLE` |
| `vela` | `compressibleInterFoam` | two compressible, non-isothermal phases, VOF on `p_rgh`, PIMPLE; see [multiphase.md](multiphase.md#compressibleinterfoam-cases) | `PIMPLE` |
| `vela` | `interPhaseChangeFoam` | a liquid and its vapour with cavitation (Kunz, Merkle, SchnerrSauer), VOF on `p_rgh`, PIMPLE; see [multiphase.md](multiphase.md#interphasechangefoam-cases) | `PIMPLE` |
| `vela` | `interPhaseChangeDyMFoam` | interPhaseChangeFoam on a moving mesh (`dynamicMotionSolverFvMesh`); see [multiphase.md](multiphase.md#interphasechangefoam-cases) | `PIMPLE` |
| `vela` | `cavitatingFoam` | transient cavitation, homogeneous equilibrium model: one liquid/vapour mixture with a barotropic compressibility (linear, Chung, Wallis), laminar, RAS or LES; see [multiphase.md](multiphase.md#cavitatingfoam-cases) | `PIMPLE` |
| `vela` | `interMixingFoam` | three incompressible fluids, two of them miscible: VOF with MULES for the immiscible phase, diffusion between the other two, laminar, RAS or LES; see [multiphase.md](multiphase.md#intermixingfoam-cases) | `PIMPLE` |
| `vela` | `interIsoFoam` | two incompressible immiscible fluids, geometric VOF with the isoAdvector method (isosurface cuts, time-integrated face fluxes), laminar, RAS or LES; see [multiphase.md](multiphase.md#interisofoam-cases) | `PIMPLE` |
| `vela` | `icoReactingMultiphaseInterFoam` | N incompressible phases with a shared temperature, VOF with MULES, species, Lee mass transfer and melting solids (VollerPrakash porosity), laminar, RAS or LES; see [multiphase.md](multiphase.md#icoreactingmultiphaseinterfoam-cases) | `PIMPLE` |
| `vela` | `cavitatingDyMFoam` | cavitatingFoam on a moving mesh (`dynamicMotionSolverFvMesh`); see [multiphase.md](multiphase.md#cavitatingdymfoam-moving-meshes) | `PIMPLE` |
| `vela` | `interCondensatingEvaporatingFoam` | a liquid and its vapour with temperature-driven condensation and evaporation (constant model), VOF on `p_rgh` with a temperature equation, PIMPLE; see [multiphase.md](multiphase.md#intercondensatingevaporatingfoam-cases) | `PIMPLE` |
| `vela` | `potentialFreeSurfaceFoam` | single-phase free-surface flow: incompressible PIMPLE on `p_gh = p - g.C` with a wave-height free surface (`waveSurfacePressure`), laminar, RAS or LES; see [multiphase.md](multiphase.md#potentialfreesurfacefoam-cases) | `PIMPLE` |
| `vela` | `potentialFreeSurfaceDyMFoam` | potentialFreeSurfaceFoam on a moving mesh (`dynamicMotionSolverFvMesh`); see [multiphase.md](multiphase.md#potentialfreesurfacefoam-cases) | `PIMPLE` |
| `vela` | `overInterDyMFoam` | interFoam (two-phase VOF on `p_rgh`, PIMPLE) on overset meshes in motion (cellVolumeWeight or inverseDistance stencil; solidBody or six-DoF zones), laminar or kEpsilon; see [multiphase.md](multiphase.md#overinterdymfoam-cases) | `PIMPLE` |
| `vela` | `multiphaseInterFoam` | any number of immiscible phases, VOF on `p_rgh` with pairwise surface tension, PIMPLE; see [multiphase.md](multiphase.md#multiphaseinterfoam-cases) | `PIMPLE` |
| `vela` | `multiphaseInterDyMFoam` | alias of `multiphaseInterFoam` (which runs on moving meshes in v1912) | `PIMPLE` |
| `vela` | `compressibleMultiphaseInterFoam` | any number of compressible, non-isothermal immiscible phases (one heRhoThermo each), VOF with dilatation sources, mixture continuity, temperature and compressible `p_rgh` equations, laminar or RAS/LES; see [multiphase.md](multiphase.md#compressiblemultiphaseinterfoam-cases) | `PIMPLE` |
| `vela` | `twoPhaseEulerFoam` | two compressible phases with their own velocities and temperatures (Euler-Euler: drag, virtual mass, heat transfer), PIMPLE; see [multiphase.md](multiphase.md#twophaseeulerfoam-cases) | `PIMPLE` |
| `vela` | `reactingTwoPhaseEulerFoam` | two compressible phases, reactingEulerFoam's algorithm (basicTwoPhaseSystem, thermalPhaseChangeTwoPhaseSystem and interfaceCompositionPhaseChangeTwoPhaseSystem, pure and multi-component gas and liquid phases (Henry dissolution), wall boiling, IATE diameters, laminar, k-epsilon, k-omega SST, mixture k-epsilon, kinetic theory, phase pressure and LES phase turbulence: drag, virtual mass, heat transfer, lift, wall lubrication, turbulent dispersion, two-resistance heat transfer with saturation-driven or species-driven mass transfer; `faceMomentum yes`; MRF zones; semi-implicit fvOptions), PIMPLE; see [multiphase.md](multiphase.md#reactingtwophaseeulerfoam-cases) | `PIMPLE` |
| `vela` | `reactingMultiphaseEulerFoam` | N compressible phases in basicMultiphaseSystem and thermalPhaseChangeMultiphaseSystem (per-phase fraction transport, pairwise drag, virtual mass, heat transfer, lift, wall lubrication, surface tension and interface compression, explicit drag in the pressure corrector, MRF, semi-implicit fvOptions, `faceMomentum yes`, saturation-driven phase change and wall boiling per phase pair), laminar, k-epsilon, k-omega SST, Smagorinsky or kEqn phases, PIMPLE; see [multiphase.md](multiphase.md#reactingmultiphaseeulerfoam-cases) | `PIMPLE` |
| `vela` | `multiphaseEulerFoam` | any number of incompressible phases with their own velocities (Euler-Euler: drag, virtual mass, surface tension), PIMPLE; see [multiphase.md](multiphase.md#multiphaseeulerfoam-cases) | `PIMPLE` |
| `vela` | `buoyantBoussinesqSimpleFoam`, `buoyantBoussinesqPimpleFoam` | buoyant Boussinesq flow with temperature on `p_rgh`, SIMPLE / PIMPLE; see [heat-transfer.md](heat-transfer.md) | `SIMPLE` / `PIMPLE` |
| `vela` | `buoyantSimpleFoam`, `buoyantPimpleFoam` | buoyant compressible flow with the energy equation on `p_rgh`, SIMPLE / PIMPLE; see [heat-transfer.md](heat-transfer.md) | `SIMPLE` / `PIMPLE` |
| `vela` | `thermoFoam` | energy transport on a frozen flow field (U, phi, rho and alphat fixed); see [heat-transfer.md](heat-transfer.md#thermofoam-energy-on-a-frozen-flow) | `SIMPLE` / `PIMPLE` |
| `velaChtMultiRegionSimple`, `velaChtMultiRegion` | `chtMultiRegionSimpleFoam`, `chtMultiRegionFoam` | multi-region heat conduction (solid regions); see [multi-region.md](multi-region.md) | `SIMPLE` / `PIMPLE` per region |
| `vela` | `porousSimpleFoam` | steady SIMPLE with the porosity zones of `constant/porosityProperties` (pressure-explicit or pressure-implicit); see [below](#poroussimplefoam) | `SIMPLE` |
| `vela` | `icoFoam`, `nonNewtonianIcoFoam` | transient laminar PISO with icoFoam's stress `-laplacian(nu,U)`; nonNewtonianIcoFoam adds `-(grad(U) & grad(nu))` with a `transportModel` viscosity | `PISO` |
| `vela` | `dnsFoam` | isotropic turbulence in a periodic box: icoFoam's PISO with v1912's random forcing; see [below](#dnsfoam) | `PISO` |
| `vela` | `shallowWaterFoam` | inviscid shallow-water equations with rotation (depth `h`, momentum `hU`), PIMPLE; see [below](#shallowwaterfoam) | `PIMPLE` |
| `vela` | `scalarTransportFoam` | passive scalar `T` carried by a frozen `U`/`phi`, with diffusivity `DT`; see [below](#basic-solvers-scalartransportfoam-and-potentialfoam) | `SIMPLE` |
| `vela` | `SRFSimpleFoam`, `SRFPimpleFoam` | steady SIMPLE / transient PIMPLE in a single rotating frame (`constant/SRFProperties`), solving the relative velocity `Urel`; see [below](#single-rotating-frame-srfsimplefoam-and-srfpimplefoam) | `SIMPLE` / `PIMPLE` |
| `vela` | `adjointShapeOptimizationFoam` | steady SIMPLE with the adjoint flow (`Ua`, `pa`) and the porosity `alpha` of duct shape optimisation; see [below](#adjointshapeoptimizationfoam) | `SIMPLE` |
| `vela` | `adjointOptimisationFoam` | steady primal and continuous adjoint flow with surface sensitivity maps (`optimisationDict`, single run); see [below](#adjointoptimisationfoam) | `SIMPLE` |
| `vela` | `solidDisplacementFoam` | linear-elastic solid displacement `D` (plane stress or strain, thermal stress); see [below](#stress-analysis-soliddisplacementfoam) | `stressAnalysis` |
| `vela` | `solidEquilibriumDisplacementFoam` | steady solid displacement through a `Dcorr` correction; see [below](#solidequilibriumdisplacementfoam) | `stressAnalysis` |
| `velaIcoUncoupledKinematicParcel`, `vela` | `icoUncoupledKinematicParcelFoam` | a kinematic particle cloud carried by a frozen `U`; see [lagrangian.md](lagrangian.md) | none |
| `velaIcoUncoupledKinematicParcel`, `vela` | `icoUncoupledKinematicParcelFoam` | a kinematic particle cloud (with soft-sphere collisions) carried by a frozen `U`; see [lagrangian.md](lagrangian.md) | none |
| `vela` | `uncoupledKinematicParcelFoam` | a kinematic particle cloud carried by a frozen compressible flow (`hePsiThermo`); see [lagrangian.md](lagrangian.md) | none |
| `velaDPM`, `vela` | `DPMFoam` | a coupled kinematic cloud in a laminar incompressible continuous phase, with the parcels' volume fraction; see [lagrangian.md](lagrangian.md) | laminar |
| `velaMPPIC`, `vela` | `MPPICFoam` | DPMFoam with an MPPIC cloud (packing, damping and isotropy models); see [lagrangian.md](lagrangian.md) | laminar |
| `vela` | `reactingParcelFoam` | compressible reacting flow on p_rgh with one reacting multiphase parcel cloud (heat transfer, liquid evaporation; one- or two-way coupled); see [lagrangian.md](lagrangian.md) | laminar |
| `vela` | `reactingHeterogenousParcelFoam` | reactingParcelFoam with solid parcels reacting with the carrier's O2 (`MUCSheterogeneousRate`); see [lagrangian.md](lagrangian.md) | laminar |
| `vela` | `simpleReactingParcelFoam` | steady compressible reacting flow with a steady two-way coupled reacting parcel cloud (dispersion, evaporation); see [lagrangian.md](lagrangian.md) | `SIMPLE` |
| `vela` | `coalChemistryFoam` | transonic compressible reacting flow with a coal cloud (devolatilisation, char burnout, radiation) and a limestone cloud, P1 radiation with cloud absorption; see [lagrangian.md](lagrangian.md) | `PIMPLE` |
| `vela` | `simpleCoalParcelFoam` | steady compressible reacting flow with a steady coal cloud (devolatilisation, char burnout, radiation); see [lagrangian.md](lagrangian.md) | `SIMPLE` |
| `vela` | `MPPICInterFoam` | interFoam with a two-way coupled MPPIC cloud and the interface force; see [lagrangian.md](lagrangian.md) | laminar, RAS |
| `vela` | `simpleSprayFoam` | steady compressible reacting flow with a steady spray cloud (evaporation, ReitzDiwakar breakup); see [lagrangian.md](lagrangian.md) | `SIMPLE` |
| `vela` | `sprayFoam` | compressible reacting flow (psiThermo) with a two-way coupled spray cloud (cone nozzle injection, evaporation, ReitzDiwakar breakup); see [lagrangian.md](lagrangian.md) | `PIMPLE` |
| `vela` | `dsmcFoam`, `dsmcInitialise` | direct simulation Monte Carlo of a rarefied gas, exact to v1912; see [dsmc.md](dsmc.md) | none |
| `vela` | `mdFoam`, `mdEquilibrationFoam`, `mdInitialise` | molecular dynamics of rigid multi-site molecules, matching v1912 to round-off; see [md.md](md.md) | none |
| `vela` | `overPotentialFoam` | potentialFoam on an overset mesh; see [below](#basic-solvers-scalartransportfoam-and-potentialfoam) | `potentialFlow` |
| `vela` | `potentialFoam` | potential flow: initial `U` and `phi` (optionally `Phi` and `p`); see [below](#basic-solvers-scalartransportfoam-and-potentialfoam) | `potentialFlow` |
| `vela` | `boundaryFoam` | steady 1D fully developed flow between two parallel walls at mean velocity `Ubar`; see [below](#boundaryfoam) | none (`PISO` entries are not read) |
| `vela` | `laplacianFoam` | transient diffusion of `T` with diffusivity `DT`; see [below](#laplacianfoam-and-financialfoam) | `SIMPLE` |
| `vela` | `overLaplacianDyMFoam` | laplacianFoam's `T` equation on a moving overset mesh; see [below](#laplacianfoam-and-financialfoam) | `SIMPLE` |
| `vela` | `moveDynamicMesh` | the mesh motion of `constant/dynamicMeshDict` alone (no flow): points, `meshPhi` and the motion solver's fields; see [Moving meshes](#moving-meshes) | `PIMPLE` (not read) |
| `vela` | `moveMesh` | the `motionSolver` of `constant/dynamicMeshDict` alone (no flow); see [moveDynamicMesh](#movedynamicmesh) | `PIMPLE` (not read) |
| `vela` | `moveEngineMesh` | the engine mesh of `constant/engineGeometry` alone (no flow); see [moveDynamicMesh](#movedynamicmesh) | none |
| `vela` | `electrostaticFoam` | electric potential `phi` and space-charge density `rho`; see [electromagnetics.md](electromagnetics.md) | none |
| `vela` | `mhdFoam` | laminar magnetohydrodynamics: PISO with the Lorentz force plus the magnetic induction `B` and its flux pressure `pB`; see [electromagnetics.md](electromagnetics.md) | `PISO`, `BPISO` |
| `vela` | `magneticFoam` | magnetic field of permanent magnets (faceZones): one potential solve, then `H` and `B`; see [electromagnetics.md](electromagnetics.md) | `SIMPLE` |
| `vela` | `financialFoam` | Black-Scholes equation for the value `V` of a commodity; see [below](#laplacianfoam-and-financialfoam) | none |
| `vela` | `overPimpleDyMFoam` | transient incompressible PIMPLE on overset meshes in motion (inverseDistance or cellVolumeWeight stencil); see [below](#overpimpledymfoam-overset-meshes) | `PIMPLE` |
| `vela` | `overSimpleFoam` | steady incompressible SIMPLE on overset meshes (inverseDistance or cellVolumeWeight stencil); see [below](#oversimplefoam-overset-meshes) | `SIMPLE` |
| `vela` | `surfactantFoam`, `sphereSurfactantFoam`, `liquidFilmFoam` | finite-area solvers on the area mesh of `constant/faMesh`: surfactant transport on a surface, a thin liquid film driven by gravity and surface tension; see [finite-area.md](finite-area.md) | `faSolution` |

```bash
vela -case path/to/pitzDaily        # application simpleFoam -> SIMPLE
vela -case path/to/cavity           # application icoFoam -> PISO
vela -solver pimpleFoam -case c     # override controlDict's application
velaSimple -case path/to/pitzDaily  # direct entry points, same options
```

`vela` reads `application` from `system/controlDict` and runs the matching
solver: `simpleFoam` with `velaSimple`'s algorithm, `pimpleFoam` and
`pisoFoam` with `velaPimple`'s, `icoFoam` and `nonNewtonianIcoFoam` with
their own momentum equations on the same PISO loop, `rhoSimpleFoam`, `rhoPorousSimpleFoam`, `rhoPimpleFoam`,
`rhoPimpleAdiabaticFoam`, `sonicFoam`, `sonicLiquidFoam` and `rhoCentralFoam` with the compressible solvers
([compressible.md](compressible.md)), `reactingFoam` and `rhoReactingFoam` with the
multi-species solver ([combustion.md](combustion.md)), `compressibleInterFoam` and
`compressibleInterFilmFoam` with the compressible two-phase solver
([multiphase.md](multiphase.md#compressibleinterfoam-cases)),
`interPhaseChangeFoam` with the cavitation solver
([multiphase.md](multiphase.md#interphasechangefoam-cases)),
`multiphaseInterFoam` with the N-phase solver
([multiphase.md](multiphase.md#multiphaseinterfoam-cases)),
`twoPhaseEulerFoam` with the Euler-Euler two-phase solver
([multiphase.md](multiphase.md#twophaseeulerfoam-cases)),
`reactingTwoPhaseEulerFoam` with the same solver in reactingEulerFoam's
algorithm ([multiphase.md](multiphase.md#reactingtwophaseeulerfoam-cases)),
`multiphaseEulerFoam` with the N-phase Euler-Euler solver
([multiphase.md](multiphase.md#multiphaseeulerfoam-cases)), the buoyant
and Boussinesq applications with the buoyant solvers
([heat-transfer.md](heat-transfer.md)), `icoUncoupledKinematicParcelFoam` with the
particle tracking ([lagrangian.md](lagrangian.md)), and `chtMultiRegionSimpleFoam` and
`chtMultiRegionFoam` with the multi-region solvers
([multi-region.md](multi-region.md)). An application VelaCFD doesn't
run stops with `unsupported [application]` and the list of those it does. `vela
-help` lists the supported applications, turbulence models, boundary
conditions, schemes and linear solvers.

Options (all executables): `-case <dir>`, `-notices all`, `-strict`,
`-help`, `-version`. `-parallel` is refused: decomposed multi-GPU runs are
planned for 0.3.

## Notices and refusals

VelaCFD never changes an answer silently. Every case setting it does not
apply exactly as OpenFOAM would is reported on standard error, after setup
and after the first iteration:

```
--> VelaCFD notice [ignored] system/controlDict: functions/streamlines: function object type streamLine is not implemented and is not run (implemented: forceCoeffs, forces, ...)
--> VelaCFD notice [unread] system/fvSolution: SIMPLE/nNonOrthogonalCorrector: this keyword was not used; did you mean nNonOrthogonalCorrectors?
```

| Kind | Meaning |
|---|---|
| `ignored` | read, but has no effect in VelaCFD (function object types not implemented yet, `libs`, GAMG `mergeLevels`, ...) |
| `approximated` | applied with a documented deviation (`pointLinear` gradients as `linear`, PPCG as PCG, GAMG agglomeration, ...) |
| `defaulted` | absent, so the default was used (listed with `-notices all`) |
| `unread` | present in a case file but never looked at by any code: usually a misspelt keyword or an option VelaCFD does not know. A misspelling of a keyword that was then defaulted gets a "did you mean" hint |

Unread entries that tutorials commonly carry for fields or algorithms the
run does not use (schemes and solver settings for other fields, models'
coefficient dictionaries, `residualControl` entries) are only counted;
`-notices all` lists them. The log ends with a count of the notices.

Anything that would give a different answer if skipped stops the run with a
named error and exit code 2: `unsupported [fvOptions]` (option types or
settings VelaCFD does not implement, see [fv-options.md](fv-options.md)),
`[fvModels]` (OpenFOAM.org `fvModels`/`fvConstraints` files), `[MRF]`
(unsupported MRF settings), `[dynamicMesh]` (a
moving or changing mesh other than the solid-body and Laplacian motions of
`pimpleFoam` cases, see [Moving meshes](#moving-meshes); solid-body motion also in decomposed runs; and the adaptive refinement of [Adaptive mesh refinement](#adaptive-mesh-refinement)), `[decomposedCase]` (only `processor*`
directories), `[application]`, `[foundationDialect]` (`foamRun`),
`[parallel]`, coupled patch types other than `cyclic`, `cyclicAMI`, `cyclicACMI`, `cyclicPeriodicAMI` and `processor` (named by their type:
`[cyclicRepeatAMI]`, ...; `[processor]` outside a `-parallel` run; `[cyclicACMI]`
or `[cyclicPeriodicAMI]` for such a pair split between processors),
`[cyclicNonuniformTransform]`, plus the existing errors for unknown schemes, boundary
conditions and models. `-strict` also stops on any `ignored` or loud
`unread` notice, which the validation gates use.

Both read `system/controlDict`, `fvSchemes`, `fvSolution`,
`constant/polyMesh`, `constant/transportProperties` (or
`physicalProperties`), `constant/turbulenceProperties` (or
`momentumTransport`; laminar if absent), and `p`, `U` and optionally `phi`
from the start time. They write `U`, `p` and `phi` (plus model fields) into
time directories that OpenFOAM and ParaView read.

## Algorithm (src/solvers)

Momentum (`UEqn.H`): `ddt(U) + div(phi,U) + turbulence->divDevReff(U)`, with
`divDevReff = -div(nuEff*dev2(T(grad(U)))) - laplacian(nuEff,U)`, relaxed
with the `equations` factor, then `solve(UEqn == -grad(p))` when
`momentumPredictor` is on (default).

Pressure (`pEqn.H`), Rhie-Chow through the HbyA flux:

1. `rAU = 1/A`, `HbyA = constrainHbyA(rAU*H, U, p)` (fixed-value U patches
   keep U on the boundary).
2. `phiHbyA = flux(HbyA)`, plus `interpolate(rAU)*ddtCorr(U, phi)` for
   transient runs (Euler and backward forms, with OpenFOAM's
   `ddtCouplingCoeff`, zero on fixed-value patches).
3. `adjustPhi` when p has no fixed level (outflow through `inletOutlet`
   patches is adjustable, as OpenFOAM's).
4. SIMPLEC: `rAtU = 1/(1/rAU - H1)` (PIMPLE limits it to `0.1/rAU`), with the
   matching `phiHbyA` and `HbyA` corrections.
5. `constrainPressure`: `fixedFluxPressure` gradients from `phiHbyA`. As in
   OpenFOAM, the patch values are not re-evaluated until the solve: the
   previous values enter the non-orthogonal correction.
6. Non-orthogonal loop on `laplacian(rAtU, p) == div(phiHbyA)`, with
   `setReference` from `pRefCell`/`pRefPoint` and `pRefValue`; the final
   pass sets `phi = phiHbyA - pEqn.flux()`.
7. Continuity errors, explicit `p` relaxation (`fields` factor), and
   `U = HbyA - rAtU*grad(p)`.

Controls honoured: `nNonOrthogonalCorrectors`, `consistent`,
`momentumPredictor`, `residualControl` (SIMPLE; first initial residual of
each field, largest component for vectors; PIMPLE in PDRFoam and
rhoPimpleFoam: `tolerance`/`relTol` per field from the second outer
iteration, as v1912 pimpleControl), `nOuterCorrectors`,
`nCorrectors`, `turbOnFinalIterOnly`; solver dictionaries `<field>` and
`<field>Final` (final outer iteration; for PISO cases only `pFinal`);
controlDict `deltaT`, `endTime`, `writeControl` (`timeStep`, `runTime`,
`adjustableRunTime`), `writeInterval`, `purgeWrite`, `adjustTimeStep`,
`maxCo`, `maxDeltaT`.

Relaxation on the final PIMPLE outer iteration uses only `<name>Final`
factors (regex keys and `default` included), so it is unrelaxed unless such
a factor is given. This matches OpenFOAM v1912 and current OpenFOAM-dev.

Steady (SIMPLE) runs whose `ddtSchemes` is not `steadyState` (for example
`default Euler;` in rhoSimpleFoam's injectorPipe tutorial) keep the time
derivative of the turbulence equations and of `scalarTransport`, as v1912's
models do: with `deltaT 1` it acts as a relaxation towards the previous
iteration's values (`rho` of compressible solvers as the previous iteration
left it). The flow equations of the SIMPLE solvers have no time derivative.

## Moving meshes

`pimpleFoam` cases with a `constant/dynamicMeshDict` that selects
`dynamicMotionSolverFvMesh` with the `solidBody` motion solver move their
mesh (OpenFOAM v1912's pimpleFoam algorithm):

```
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolver    solidBody;
cellZone        rotor;          // none, or no cellZone entry: the whole mesh
solidBodyMotionFunction  rotatingMotion;
origin (0 0 0); axis (0 0 1); omega 6.2832;
```

Motion functions: `rotatingMotion` (the angle is the integral of `omega` from
0: a constant, a linear `table` that covers the whole run, or a
`polynomial`, the Function1 types OpenFOAM v1912 integrates), `linearMotion`
(`velocity`), `oscillatingLinearMotion` (`amplitude`, `omega`),
`oscillatingRotatingMotion` (`origin`, `omega`, `amplitude` in degrees about
x, y and z, applied as Rx Ry Rz), `SDA` (ship roll about x through `CofG`
with sway and heave, scaled by `lamda`), `tabulated6DoFMotion` (`CofG`, and
a `timeDataFileName` table of `(t ((x y z) (rx ry rz)))` translations and
Euler angles in degrees, spline interpolated as OpenFOAM's
interpolateSplineXY; times outside the table stop the run) and
`multiMotion` (sub-dictionaries
each naming a function, composed so that the last listed acts first). The
coefficients may sit in a `<function>Coeffs` sub-dictionary. The moved points
of the sloshingTank2D (SDA) and testTubeMixer (multiMotion) tutorials match
OpenFOAM v1912's `moveDynamicMesh` to 1e-14.

Each time step, at the first outer corrector (every one with
`moveMeshOuterCorrectors yes`), the points of the zone's cells are moved
rigidly from their initial positions to those of the new time. The face
and cell geometry, the `cyclicAMI` weights (on curved sliding interfaces
too) and the matrix addressing are rebuilt, and each face's swept volume
over the step gives the mesh flux `meshPhi`. With `correctPhi` (default on)
the flux becomes that of the mesh-face velocity `Uf` through the moved
faces, made divergence free by a `pcorr` Laplacian (solver settings
`pcorr`), and then relative to the mesh motion. `ddt` uses the old cell
volumes, the pressure equation's flux correction uses `Uf`'s old time level
and, after each pressure correction, `Uf` takes its normal part from the new
flux (`fvc::correctUf`). `movingWallVelocity` walls move with the mesh.
The moved points are bit-identical to OpenFOAM's (the rotation is built
from the same quaternion).

The `velocityComponentLaplacian` motion solver moves the points with one
velocity component found from a Laplace equation on the current mesh:

```
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolver    velocityComponentLaplacian;
component       x;
diffusivity     directional (1 200 0);   // or uniform
```

Each move solves `laplacian(diffusivity, cellMotionUx) = 0` (scheme
`laplacian(diffusivity,cellMotionU)`, solver `cellMotionUx`, or
`cellMotionUxFinal` when the move falls in the final outer corrector). Its
fixed patches take the average of the point values of `0/pointMotionUx`
(`fixedValue`, `uniformFixedValue`); `slip` and the other point patches
leave it free. The point conditions of every Laplacian motion solver are
`fixedValue`, `uniformFixedValue`, `timeVaryingUniformFixedValue` (an
interpolationTable `file`, outOfBounds `warn` by default), `zeroFixedValue`,
`oscillatingDisplacement` (`amplitude sin(omega t)`), `oscillatingVelocity`
(`(p0 + amplitude sin(omega t) - x)/deltaT`), `angularOscillatingDisplacement`
and `angularOscillatingVelocity` (the points `p0` rotated about `axis`
through `origin` by `angle0 + amplitude sin(omega t)`, as a displacement or
as the velocity that reaches it in one step), `waveDisplacement`
(`amplitude cos(omega t - waveNumber & x)` of the current points),
`waveMaker`, `slip`, `fixedNormalSlip` and `zeroGradient`. `p0` is read from
the condition when written (OpenFOAM v1912 writes it), else taken from the
patch points at the start; the oscillating velocity and angular conditions
need a `value` (v1912 evaluates them before `p0` is set without one). `uniformInterpolatedDisplacement`
(`field`, `interpolationScheme linear`) blends the point field `field` of
the two time directories around the current time (`constant` counts as time
0; directories are found at the start; outside them the end field holds),
taking its values after its own fixed patches are applied.
`surfaceSlipDisplacement` (`geometry` of `triSurfaceMesh` surfaces in
`constant/triSurface`, `followMode nearest|pointNormal|fixedNormal`,
`projectDirection`, optional `wedgePlane` and `frozenPointsZone`) moves the
patch points, after the interpolation, onto the surface: the nearest point,
or the closer hit along the current point normal or `projectDirection`.
`sixDoFRigidBodyDisplacement` (the body of `sixDoFRigidBodyMotion`:
`mass`, `momentOfInertia`, `centreOfMass`, restraints, constraints,
`solver`, `rho`/`rhoInf`, `g`) moves the patch points with a rigid body
driven by the fluid force on the patch and its own `g`, solved once per
time step; `uncoupledSixDoFRigidBodyDisplacement` feels no fluid force and
no gravity. Both write the body state into the condition, so a restart
continues the motion. The directional diffusivity of a face is `n & (d * n)` for
its unit normal `n`. The solution is interpolated to the points with
inverse-distance weights (cell centres for internal points, boundary-face
centres for points on non-empty patches), the fixed point values are
applied and the points move by `deltaT` times the point velocity. Wedge
and planar two-dimensional meshes keep their points on the wedge or empty
planes (OpenFOAM's `twoDPointCorrector`), and the wedge patch transforms
follow the moved points. `cellMotionUx`, `pointMotionUx` and `Uf` are
written with the other fields.

`displacementLaplacian` solves `laplacian(diffusivity, cellDisplacement) = 0`
(scheme `laplacian(diffusivity,cellDisplacement)`, solver
`cellDisplacement`) with the fixed values of `0/pointDisplacement`,
interpolates it to the points the same way, applies the fixed values and
the point constraints (slip patches: no displacement along the point
normal; wedge, symmetryPlane and empty patches: none along the patch
normal; points on two or three such patches keep only the line or no
displacement), and puts the points at their initial positions plus the
displacement:

```
motionSolver    displacementLaplacian;
displacementLaplacianCoeffs { diffusivity inverseDistance (movingWall); }
```

The point conditions of `displacementLaplacian` are `fixedValue`,
`uniformFixedValue`, `oscillatingDisplacement`, `slip`, `fixedNormalSlip`,
`zeroGradient` and `lumpedPointDisplacement`. `lumpedPointDisplacement`
(OpenFOAM v1912's lumpedPointMotion, tutorial
incompressible/lumpedPointMotion/building) couples a structure modelled as
lumped points with an external program through files, set up in
`system/lumpedPointMovement`: the lumped points lie along `axis` at
`locations`, and the patch faces are split into one zone per lumped point
by their initial centre's position along the axis (thresholds at
`division` of the way to the next location). Once per time step, before
the displacement solve, the pressure force (`forces { p; pRef; rhoRef; }`,
rhoRef times the kinematic pressure for incompressible solvers) and its
moment about the lumped point (relative to `centre`, by default the
centre of the patches' bounding box projected off the axis) on each zone
are written to `<commsDir>/<outputName>` (`dictionary` or `plain`
`outputFormat`, scaled by `scaleOutput`) and appended to `logName`; the
lock file `<commsDir>/OpenFOAM.lock` is removed, and the run waits (up to
`timeOut` seconds) until the external program has written the new
positions and Euler angles (`order`, default `zxz`, `degrees`) of the
lumped points to `<commsDir>/<inputName>` (`inputFormat`, scaled by
`scaleInput`, relaxed by `relax`) and created the lock file again
(`initByExternal yes`: the external program answers first). A lock file
containing `action=writeNow`, `noWriteNow` or `nextWrite` stops the run
that way. Each patch point then moves with the lumped points interpolated
linearly along the axis (rotated by the interpolated rotation about the
interpolated point; beyond the end locations, the end point's motion).
`lumpedPointMovement -slave` (OpenFOAM's utility, which replays a
response table, or `vela lumpedPointMovement -slave`; see
[utilities.md](utilities.md)) can drive VelaCFD unchanged; `interpolationScheme` must be
`linear`, and decomposed runs are refused for now. A relative `commsDir`
is relative to the working directory, as in OpenFOAM, so run VelaCFD from
the case directory or use `<case>/comms`. The tutorial's steady case runs
unchanged too: static-mesh applications (`simpleFoam`, `potentialFoam`,
`icoFoam`, ...) ignore `constant/dynamicMeshDict` as OpenFOAM does, and the
steady settings come from `${_${FOAM_EXECUTABLE}}` in its dictionaries.

`velocityLaplacian` solves the same equation for the point velocity vector
(`cellMotionU`, `0/pointMotionU`, scheme `laplacian(diffusivity,cellMotionU)`)
and moves the current points by `deltaT` times it, with the point
constraints above. `displacementComponentLaplacian` (`component x|y|z`)
solves for one displacement component (`cellDisplacementx`,
`0/pointDisplacementx`, scheme `laplacian(diffusivity,cellDisplacement)`)
and sets that coordinate to its initial value plus the displacement. It
needs `applyPointLocation false;` (v1912's default, `true`, reads a
`pointLocation` field, which VelaCFD refuses for now).

`solidBodyDisplacementLaplacian` adds a solid-body motion
(`solidBodyMotionFunction` and its coefficients, optionally `cellZone`, in
`solidBodyDisplacementLaplacianCoeffs`, as for `solidBody`): the points are
the initial points moved by the solid body plus the displacement.

`displacementSBRStress` (coefficients in `displacementSBRStressCoeffs`,
with a `diffusivity`) solves the solid-body-rotation stress equation for
the cell displacement instead of the Laplacian: twice the diffusivity in
the Laplacian plus the explicit divergence of the diffusivity times
`Sf & (grad(d)^T - grad(d)) - Sf tr(grad(d))`, the gradient taken with the
boundary values of the previous step, as OpenFOAM v1912 does.
`surfaceAlignedSBRStress` is refused for now.

`dynamicFvMesh dynamicMultiMotionSolverFvMesh` runs one motion solver per
cellZone (entries of `dynamicMultiMotionSolverFvMeshCoeffs`, each with
`solver`, `cellZone` and the solver's coefficients); each moves the points
of its zone's cells, in order, so a point in two zones takes the later
solver's position. A `libs ("libfvMotionSolvers.so")` entry in controlDict
(which v1912 needs to find the Laplacian solvers there) is accepted.

Laplacian motion on meshes with `cyclicAMI` patches: the cell equation is
coupled across them as for any field, and their points are not shared
(OpenFOAM's point interpolation does not synchronise them). A motion point
field may override a `cyclic` or `cyclicAMI` patch with a plain condition
(`patchType cyclicAMI; type fixedValue;`, as the relativeMotion tutorial
does to keep a zone apart): as OpenFOAM v1912, the motion equation then
sees a boundary there that keeps the coupled delta, while the gradient in
its non-orthogonal correction and the distance diffusivities still
interpolate across the interface. Not in decomposed runs yet. The point
condition `solidBodyMotionDisplacement` (a `solidBodyMotionFunction` with
its coefficients) moves the patch's initial points by that motion, and a
`uniformFixedValue` condition in the cell field file (`0/cellDisplacement`)
is used where the points are fixed, as v1912 reads it.

The point condition `surfaceDisplacement` (projectMode `fixedNormal`)
projects the patch points along `projectDirection` onto a `triSurfaceMesh`
(STL, gzipped or not) once per time step and moves each point towards the
hit by at most `deltaT*velocity` per component, as the SnakeRiverCanyon
tutorial does. `pointNormal`/`nearest` projection, `wedgePlane` and
`frozenPointsZone` are refused.

Diffusivities: `uniform`, `directional (dx dy dz)` and
`inverseDistance (patches)`, one over the meshWave distance to the listed
patches (exact near the patches, interpolated linearly to the faces; the
patches' own faces get 1/SMALL, which makes the solver's normalised
residual tiny from the first iteration, in OpenFOAM too, so give the
`cellDisplacement` solver a `minIter` when the motion matters),
`inverseVolume (patches)`, one over the cell volume interpolated linearly
to the faces, `inverseFaceDistance (patches)`, one over the face-cell wave
distance from each face centre to the patches' face centres (the patches'
own faces take their cell's), `inversePointDistance (patches)`, one over
the mean, over the face's points, of the point-edge wave distance to the
patches' points (the patches' own faces take the mean over their cell's
points), `motionDirectional (dx dy dz)` (`velocityLaplacian` only, as in
OpenFOAM), directional along the cell motion velocity of the previous
solve (the first step solves once more with the uniform diffusivity
first, as v1912 does), `file <name>`, a surfaceScalarField read once from
`constant/<name>`, and the wrappers `quadratic <diffusivity>` (the square) and
`exponential <alpha> <diffusivity>` (exp(-alpha/diffusivity)), e.g.
`quadratic inverseDistance (movingWall)`. With `moveMeshOuterCorrectors
yes` the Laplacian solvers move the mesh in every outer corrector, solving
`cellMotionUxFinal` / `cellDisplacementFinal` in the last one:
`velocityComponentLaplacian` moves the points on from where the previous
corrector left them, `displacementLaplacian` sets them from the initial
points, as OpenFOAM v1912 does. `frozenPointsZone <pointZone>` in
`displacementLaplacianCoeffs` keeps the zone's points at their initial
positions (the displacement solve is unchanged); OpenFOAM v1912's
`velocityComponentLaplacian` does not read it, so VelaCFD reports it as
ignored there. `fvOptions` in the motion coefficients is refused for now.
The Laplacian solvers work through translational cyclic patches and in
decomposed runs: the cell motion equation couples across them, and a point
on a cyclic or processor patch is interpolated from the cells of every side
that holds it, so that all copies move alike (OpenFOAM stops if the two
sides of a cyclic stop matching). The `inverseDistance` and
`inverseVolume` diffusivities are interpolated linearly across cyclic and
processor faces (the wall distance wave crosses them too). A cyclic may
meet processor faces or be split between processors (processorCyclic):
every copy of a point, on any process and either side of the cyclic, takes
one value. Rotational cyclics and cyclicAMI are still refused with the
Laplacian solvers.

### Rigid bodies moved by the flow (sixDoFRigidBodyMotion)

```
dynamicFvMesh       dynamicMotionSolverFvMesh;
motionSolverLibs    (sixDoFRigidBodyMotion);
motionSolver        sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{
    patches         (floatingObject);   // the body's surface
    innerDistance   0.05;               // points move with the body within this distance
    outerDistance   0.35;               // and stay put beyond this one
    centreOfMass    (0.5 0.45 0.35);
    mass            15;
    momentOfInertia (0.3625 0.425 0.1625);  // principal moments about the centre of mass
    rho             rhoInf;             // incompressible: rhoInf scales p and the viscous stress
    rhoInf          1000;
    accelerationRelaxation 0.7;
    solver          { type Newmark; }   // or symplectic, CrankNicolson
    constraints     { ... }             // line, axis
    restraints      { ... }             // linearSpring, linearDamper, linearAxialAngularSpring,
                                        // sphericalAngularSpring, sphericalAngularDamper
}
```

A rigid body bounded by the listed patches moves under the fluid force and
moment on those patches (pressure and viscous, as the `forces` function
object integrates them, from the fields at the start of the step, the
moment about the body's centre of rotation), its weight (`g` in the
coefficients, else `constant/g` in the p_rgh solvers) and its restraints,
limited by its constraints, as OpenFOAM v1912's `sixDoFRigidBodyMotion`
does: the integrators (`Newmark` with `gamma` and `beta`, `symplectic`,
`CrankNicolson` with `voc` and `aoc`), `accelerationRelaxation` and
`accelerationDamping`, the body-frame angular momentum and the split
rotation update, and each restraint were matched to round-off against
v1912 on probe cases. The mesh points move with the body with a weight
that is 1 within `innerDistance` of the body's patch points and falls to 0
at `outerDistance` (a cosine of the distance), the rotation interpolated
by quaternion slerp; points on `fixedValue` patches of `pointDisplacement`
keep their values. With `moveMeshOuterCorrectors yes` each outer corrector
solves the step again from its start, with the forces of the latest
fields. `updateControl timeStep; updateInterval 1;` (v1912's controlled
mesh update, the default: the body moves every step) is accepted; other
update controls are refused. The body state is written to `<time>/uniform/sixDoFRigidBodyMotionState`
(and `pointDisplacement` with the fields), and a restart reads it. interFoam
takes `rho rho;` (the mixture density; p is the static pressure);
rhoPimpleFoam takes the pressure in Pa and the compressible viscous stress
whatever `rho` names, as v1912's forces do. Decomposed runs sum the force
over the processors and weight each point by its distance to the nearest
body point on any processor. The `plane` constraint (`normal`, optional
`centreOfRotation`) keeps the translation in the plane normal to `normal`;
`point` (optional `centreOfRotation`) removes the translation and
`orientation` the rotation. As in v1912 the initial `velocity` and
`angularMomentum` are not constrained, and Crank-Nicolson turns the body by
`voc` pi + (1 - `voc`) pi0 over the whole time step (neither constrained
again nor damped), so the first step after a start turns by the given
angular momentum even about constrained axes. Other restraints are refused
for now.

### Rigid bodies on joints (rigidBodyMotion)

```
dynamicFvMesh       dynamicMotionSolverFvMesh;
motionSolverLibs    (rigidBodyMeshMotion);
motionSolver        rigidBodyMotion;
rhoInf              1000;               // v1912 reads rhoInf here, at the top level
rigidBodyMotionCoeffs
{
    rho             rhoInf;             // or the density field (interFoam: rho, the default)
    accelerationRelaxation 0.7;
    solver          { type Newmark; }   // or symplectic, CrankNicolson
    nIter           1;                  // solves per step (each from the step's start)
    restraints      { ... }             // linearSpring, linearDamper, linearAxialAngularSpring,
                                        // sphericalAngularDamper, prescribedRotation
    bodies
    {
        floatingObject
        {
            type            cuboid;     // or sphere, rigidBody (mass, centreOfMass, inertia)
            parent          root;
            mass            15;
            L               (0.3 0.2 0.5);
            centreOfMass    (0 0 0.25);
            transform       (1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1);
            joint           { type composite; joints ({ type Py; } { type Ry; }); }
            patches         (floatingObject);
            innerDistance   0.05;
            outerDistance   0.35;
        }
    }
}
```

One body attached to the root by a chain of joints (`Px`, `Py`, `Pz`,
`Pa`, `Rx`, `Ry`, `Rz`, `Ra`, `Pxyz`, `Rxyz`, `Ryxz`, `Rzyx`, or a
`composite` of them) moves under the fluid force and moment on its patches,
its weight and its restraints, as OpenFOAM v1912's `rigidBodyMotion` does:
the joint-space equations of motion, the Newmark, symplectic and
Crank-Nicolson integrators with `accelerationRelaxation` (applied at every
solve, the first included), the `cuboid`, `sphere` and `rigidBody` bodies
with their initial `transform`, and each restraint (the `linearSpring`
attachment point in the body frame) were matched to round-off against v1912
on probe cases. The mesh points follow the body with the same
inner/outer-distance weight as `sixDoFRigidBodyMotion`, the rotation
interpolated by quaternion slerp; points on `fixedValue` patches of
`pointDisplacement` keep their values. `symmetryPlane` patches (both rigid
body solvers, serial runs) take the mean of each point's displacement and
its mirror image, patch by patch in patch order, and points on the edges of
symmetry planes then get the combined constraint (sliding along the line
where two planes meet, fixed where three do), as v1912's
constrainDisplacement (DTCHullMoving). The joint state (`q`, `qDot`,
`qDdot`) is written to `<time>/uniform/rigidBodyMotionState` and read on a
restart.

Bodies may form a tree: a body's `parent` names a body defined before it,
its `transform` is relative to the parent's frame (after the parent's
joints) and its joints follow; `q` lists the bodies' joints in the order
the bodies are defined. Each body with `patches` takes the fluid force on
them (bodies without patches move only through the joints and restraints)
and moves the mesh points within its distances; a point within the
distances of two bodies is refused for now. `nIter` repeats each solve
from the step's start, evaluating the forces of restraints at the previous
solve's state (the fluid force stays the one taken at the step's start,
about its point of application).

`prescribedRotation` (`body`, `axis`, `omega` a vector Function1 of time,
`referenceOrientation`) drives the body's rotation about `axis` as v1912
does: a moment 0.5 |I| ((omega - w) . axis)/deltaT along `axis`, with |I|
the Frobenius norm of the body's inertia about its centre of mass, w the
body's angular velocity in its own frame, omega taken at the end of the
step, and no moment while the body's direction normal to the axis is
exactly that of `referenceOrientation` (so a body starting in its
reference orientation gets none in the first solve).

The quaternion (`Rs`, `floating`) joints, `accelerationDamping`, `mergeWith`
and other restraints are refused for now (rhoPimpleFoam and decomposed runs
work as for `sixDoFRigidBodyMotion`).

Turbulence: every RAS, LES and DES model follows the mesh: the
wall-function near-wall distances, the wall distance (with its normals for
the Reynolds-stress wall reflection), the LES filter widths (also the van
Driest, IDDES and SAS deltas) and the simple LES filter are recomputed after
each move, and `divU` uses the absolute flux.

The moved points are written to `<time>/polyMesh/points` and the mesh flux
to `<time>/meshPhi`. A run restarts from a written time as OpenFOAM's does:
the points from `<time>/polyMesh/points` (displacements stay relative to
`constant/polyMesh/points`), `Uf`, the point motion field and, as the
solver's initial guess, the cell motion field; with `adjustTimeStep` the
time step continues from `<time>/uniform/time` (this holds for every
solver).

### Free-surface tracking (interfaceTrackingFvMesh)

`dynamicFvMesh interfaceTrackingFvMesh;` moves a free-surface patch with
the flow, as in the `contactAngleCavity` tutorial: run `blockMesh` and
`makeFaMesh` with OpenFOAM (VelaCFD reads the finite-area patch from
`constant/faMesh`), then `vela`. The surface is followed through control
points that move with the relative flux through each surface face; the
surface points are rebuilt from them, meeting the walls at the angle in
`0/contactAngle` (without that file, as in `sloshing2D`, the end points
take the end control points' height and no `contactAngle` is written), and
the velocityLaplacian motion solver moves the rest of
the mesh. `U` on the surface is `freeSurfaceVelocity` (the tangential
stress-free and continuity conditions) and `p` is `freeSurfacePressure`
(`pa`, surface tension `sigma` from `transportProperties`, gravity from
`constant/g`). Each written time also holds `Us`, `controlPoints`,
`fsNetPhi` and `contactAngle`. The `backward` time scheme works on moving
meshes (also for the other motion solvers), with OpenFOAM's mesh flux for
the relative flux.

Checked against OpenFOAM v1912 on the tutorial (fields agree to about 1e-8
after 50 steps; the whole 0.2 s run to OpenFOAM's 6 written digits) and on a
sloshing variant with a 90 degree contact angle (about 1e-11), and on
`sloshing2D` with a tilted gravity in place of its compiled `makeWave`
(about 1e-11). `pointNormalsCorrectionPatches (left right)` takes the
wall's normal out of the end points' normals. OpenFOAM
starts the two end control points about 6e-12 off the face centres for
reasons not matched, which is the 1e-8.

Closed surfaces and `normalMotionDir` (the `contaminatedDroplet2D`
tutorial) use OpenFOAM's finite-area geometry: point and edge normals,
curvature, least-squares surface gradients (made once, as in v1912, and not
updated when the surface moves), control points that move along the face
normals and start from a volume-conserving offset, and points placed by a
least-squares plane fit through the neighbouring control points. With
`surfactantProperties` the surface concentration `Cs` is solved on the
surface and, for a soluble surfactant, the bulk concentration `C` in the
liquid (fixed gradient on the surface from adsorption and desorption); the
surface tension follows `Cs`. Run the tutorial's `makePerturbation` step
with OpenFOAM, or `tests/solvers/droplet_perturbation.py` and one
`moveDynamicMesh` step. The tutorial's `skewCorrected linear`
convection and default interpolation (the fluxes, `Uf`, `interpolate(rAU)`
and the ddtCorr old-time flux) follow OpenFOAM's skewness correction:
`skewCorrectionVectors & linear(Gauss linear grad)` on a mesh whose
`max(|scv| deltaCoeffs)` reaches 1e-5 (single-domain meshes without
coupled patches). Checked against v1912
over 25 steps (about 1e-12, gate interfaceSurfactant), with and without
surfactant; v1912 itself goes unstable on this tutorial at about 1.4 ms,
and VelaCFD diverges at the same step.

Only two-dimensional surfaces, empty `fixedFreeSurfacePatches`, laminar
Newtonian flow and the velocityLaplacian motion solver; on the finite-area
path also no `smoothing`, `rigidFreeSurface`, contact-angle file or
non-reflecting patches; other set-ups are refused with
`[interfaceTracking]`. A restart continues as OpenFOAM's does: the
surface velocity `Us` and the control points start afresh (OpenFOAM does
not read them back), and with `backward` the previous levels `U_0`, `Uf_0`
and `V0` are read.
Put the library in `dynamicMeshDict` (`dynamicFvMeshLibs
(interfaceTrackingFvMesh);`) rather than `libs` in `controlDict` to run with
`-strict`.

`cyclicACMI` pairs may slide (oscillatingInletACMI2D): the overlap, the
scaled face areas and the wall functions' share of the uncovered faces follow
every move, and old-time fields are interpolated across the pair with the new
weights (gate oscillatingInletACMI2D, 1e-10).

Not yet: the other mesh-motion solvers and diffusivities, coupled patches with the
Laplacian solvers, other motion
functions, the `CrankNicolson` time scheme on a moving mesh outside
pimpleFoam, interFoam and interIsoFoam (see
[numerics.md](numerics.md#schemes-fvschemes)), decomposed moving `cyclicACMI` pairs,
decomposed runs with the Laplacian solvers, and moving meshes in solvers other than
`pimpleFoam` (each refused with `[dynamicMesh]`).

### moveDynamicMesh

`vela moveDynamicMesh` (application `moveDynamicMesh`) moves the mesh of
`constant/dynamicMeshDict` over the run's times without solving any flow,
as OpenFOAM v1912's utility does, and writes `<time>/polyMesh/points`,
`meshPhi` and the motion solver's cell and point fields. The motion
solver's equations take their non-`Final` settings (the move happens
outside the PIMPLE loop). Motions that need a flow (sixDoF and rigid
bodies, lists of motion solvers, `interfaceTrackingFvMesh`) and adaptive
refinement are refused. `-overwrite` (v2412 and later) moves the mesh one
step and writes the moved points to the mesh's own instance
(`constant/polyMesh`, with empty `cellZones`/`faceZones`/`pointZones`
files where there are none) and the fields to the time directory, without
checking the mesh (refused with function objects, in a decomposed run or
with the mesh in the start time directory; gate
`moveDynamicMeshOverwrite2606`). As OpenFOAM's utility, it reads no
`MRFProperties` or `fvOptions`. `-checkAMI` is not supported. Validation: movingConeMoveDynamicMesh and relativeMotion (the
box2D tutorial with `inverseFaceDistance (wing2)`, 5 steps, ~1e-16; the
tutorial's own `inverseDistance` puts 1/SMALL on the wing faces and leaves
OpenFOAM's answer itself solver-dependent at 3e-7) and SnakeRiverCanyon
(surfaceDisplacement with displacementSBRStress, linear `inverseDistance`
and a converged PCG, 3 steps) in
tests/solvers/openfoam_validation.sh.

`vela moveMesh` (application `moveMesh`) is OpenFOAM's older utility: it
reads only the `motionSolver` of `constant/dynamicMeshDict` (whatever
`dynamicFvMesh` says) and otherwise does as `moveDynamicMesh`; the motion
solver's equations also take their non-`Final` settings (v1912 does so
with or without a `PIMPLE` dictionary). Validation: movingConeMoveMesh
(dynamicFvMesh set to staticFvMesh) in tests/solvers/openfoam_validation.sh.

`vela moveEngineMesh` (application `moveEngineMesh`) moves the engine mesh
of `constant/engineGeometry` (layered, as the engine solvers do) with a
fixed time step and writes the points and `meshPhi`; `fvSolution` is not
read. Validation: freePistonMoveEngineMesh (2 ms, bit-identical) in
tests/combustion/engine_validation.sh.

## Adaptive mesh refinement

`pimpleFoam`, `interFoam` and `rhoPimpleFoam` cases with a `constant/dynamicMeshDict` that
selects `dynamicRefineFvMesh` refine and unrefine hexahedral cells as
OpenFOAM v1912 does:

```
dynamicFvMesh   dynamicRefineFvMesh;
dynamicRefineFvMeshCoeffs
{
    refineInterval  1;
    field           alpha.water;
    lowerRefineLevel 0.001;
    upperRefineLevel 0.999;
    unrefineLevel   10;
    nBufferLayers   1;
    maxRefinement   2;
    maxCells        200000;
    correctFluxes   ((phi none) (nHatf none) (rhoPhi none) (alphaPhi0.water none) (ghf none));
    dumpLevel       true;
}
```

The mesh changes at the start of every `refineInterval`-th step. A cell is
refined when one of its points lies strictly between `lowerRefineLevel` and
`upperRefineLevel` (point values are the plain mean of the point's cells),
its level is below `maxRefinement`, and the mesh stays 2:1 balanced across
faces; `nBufferLayers` layers of neighbours follow. Split points whose
cells all lie below `unrefineLevel` (and none was just refined) merge back.
The new cells copy their parent's values, sub-faces their parent face's
value, and merged cells take the volume-weighted mean of their children;
fluxes on new internal faces are interpolated as OpenFOAM does, and
`correctPhi` then makes the flux conservative. The solver is rebuilt on
each new mesh and carries on with the same time step, run state and
starting-mesh constants (the `pRefPoint` cell, interFoam's `deltaN`).

The mesh is written to `<time>/polyMesh` with `cellLevel`, `pointLevel`,
`level0Edge` and `refinementHistory`, and with `dumpLevel` a `cellLevel`
field. `tests/solvers/compare_refined.py` compares two such runs by cell
and face position.

`pimpleFoam` runs refinement with the RAS models `kEpsilon`, `RNGkEpsilon`,
`realizableKE`, `kOmega`, `kOmegaSST` and `SpalartAllmaras`, and the LES models
`Smagorinsky`, `kEqn` and `WALE` with the `cubeRootVol` delta. Turbulence
fields are mapped like the flow fields, and the mapped `nut` is kept until
the model's next correction. In the step after a change v1912 takes the
`kEpsilon` epsilon production as `C1 Cmu k G/nut` rather than
`C1 G epsilon/k`, and VelaCFD does the same. `realizableKE` drives `k` to
`kMin` in some cells, where `epsilon/k` dominates the residual's
normalisation, so a `k` solve can stop after one iteration with a result
that depends on the preconditioner. To compare such a run with OpenFOAM,
give the `k` solver a `minIter`.

`rhoPimpleFoam` (single-component thermo; laminar or the RAS models
`kEpsilon`, `RNGkEpsilon`, `realizableKE`, `kOmega` and `kOmegaSST`) refines as v1912's
does: `divrhoU` is taken on the mesh before the change and mapped, `phi`
is rebuilt from the mapped `rhoUf`, and the compressible `correctPhi`
(`ddt(psi, pcorr)`) makes it match `divrhoU`. The thermo's own fields
(`he`, `psi`, `mu`, `alpha`, the thermodynamic density) are mapped as they
are until the next thermo correction, so a merged cell's `psi` is the mean
of its children's, not `psi` of the mean temperature. Old-time levels that
v1912 creates lazily (`K_0` only when the energy equation first asks for
it, after the momentum predictor has updated `K`) keep their mapped values
across the change, so a refinement does not act as a restart (gates
cavityRefineRho, cavityRefineRhoRestart, cavityRefineRho_kOmegaSST and
cavityRefineRho_kEpsilon in
`tests/compressible/openfoam_validation.sh`). On the step after a
refinement, children hold their parent's exact value; a TVD scheme
(`limitedLinear`, `vanLeer`) between two such equal values picks its
limit from the sign of a round-off-sized gradient, in OpenFOAM too, so
such runs agree with v1912 only to that round-off.

`interFoam` with `correctPhi no` keeps the mapped `phi`, and its first
alpha solve after a change uses the interface normal flux `nHatf` as
mapped (new internal faces interpolated like `phi`), as v1912 does; the
mixture is updated after that solve (gate damBreakWithObstacle_noCorrectPhi
in `tests/multiphase/openfoam_validation.sh`).

A 2-D mesh (`empty` front and back) is refined in 3-D, as OpenFOAM v1912
does: a refined cell gets 8 children, so the mesh gains cell layers
between the `empty` patches, which stay empty.

A run restarts from a refined mesh as OpenFOAM does: `<time>/polyMesh`
(written with its `cellLevel`, `pointLevel` and `refinementHistory`) is
the mesh, and its refinement can be undone later. VelaCFD rebuilds the
refinement tree by refining `constant/polyMesh` again, cell by cell, to
the written mesh (a cell was split if the written mesh has a point of the
next level at its centre), then continues on the written mesh's own
numbering.
VelaCFD writes `refinementHistory` and `level0Edge` too, so OpenFOAM can
restart from a mesh refined by VelaCFD (gate cavityRefine2DFromVela).

`constant/polyMesh` may itself be refined (by `refineHexMesh`, with
`cellLevel`, `pointLevel` and `refinementHistory` next to it), and its
refined cells can be merged back to their unrefined parents, as v1912 does.
VelaCFD rebuilds the unrefined base mesh from the level-0 corners of each
refinement tree, then refines it again to the given mesh (gates
cavityRefineFromRefined and cavityRefineFromRefinedRestart, a cavity box
refined twice).

A `constant/polyMesh` with `cellLevel` and `pointLevel` but no
`refinementHistory` (a snappyHexMesh mesh whose history was deleted, as
the interFoam RAS motorBike tutorial does) is refined as v1912 does: every
cell is a root, so cells of the starting mesh are never merged, while
cells refined during the run can be. Each cell's 8 anchors (corner points
of level at most the cell's) and the hanging points of its split faces and
edges are found from the face topology, so snapped cells, whose hanging
points are off the straight edges, work too; cells, faces and edges that
are not hex-like are protected as in v1912. `level0Edge` is read when
present. Restarts and decomposed runs from such a mesh are refused for now
(gate motorBikeRefine in the interFoam validation, 4 refining steps of the
tutorial).

cellZones are kept through the changes (a refined cell's children stay
in its zone, a merged cell takes its children's), so MRF zones and zone
fvOptions work; an MRF zone with rotating walls (boundary faces outside
`nonRotatingPatches`) is refused, as v1912 sets their velocity
differently after a refinement. faceZones and pointZones follow the mesh
as in v1912: the parts of a split face keep its zone and flip (as they
are, also where a part's owner and neighbour swap), a merged face takes
its parts' zone, new faces inside a refined cell and new points are in no
zone, and a face or point listed in several zones keeps only the first
(gate prismRefineZones).

`cyclic` and `cyclicSlip` patches (translational or rotational) are refined as v1912 refines them: when a
cell next to the cyclic is split, the partner face on the other side is
split into the same four parts (the partner cell keeps its level), and
2:1 consistency and the buffer layers reach across the coupling (gates
cyclicRefine, cyclicRefine3D, cyclicRefineRotational and
cyclicSlipRefineRotational; restarts from a
refined cyclic mesh: cyclicRefine3DRestart, cyclicRefine3DFromVela,
cyclicRefineRotationalRestart, cyclicRefineRotationalFromVela).
`cyclicAMI` patches are refined as v1912 refines them: the refinement does
not reach across the AMI (each side is split on its own, so the faces stop
matching), and the AMI weights are rebuilt on each new mesh (gate
cyclicAMIRefineRotational and its restarts).

Function objects follow the refined mesh as v1912's do: `probes` find
their cells again, `surfaceFieldValue` (patches) writes its header again
with the new faces and area, `volFieldValue` keeps the header of the
starting mesh, and `fieldAverage` means are mapped like the solver's
fields. Supported: `probes`, `forces`, `forceCoeffs`, `fieldMinMax`,
`volFieldValue`, `surfaceFieldValue` (patch), `fieldAverage`,
`solverInfo`, `residuals`, `vorticity`, `Q`, `CourantNo`, `enstrophy`,
`pressure`, `wallShearStress`, `yPlus`, `writeObjects`, `timeInfo`,
`continuityError`, the field operations (`mag`, `magSqr`, `components`,
`grad`, `div`, `add`, `subtract` and the like), `PecletNo`, `zeroGradient`,
`surfaceInterpolate`, `flux`, `fieldExtents`, `histogram`,
`writeDictionary`, `systemCall`, `abort` and `sets` with
`interpolationScheme cell` (sampled again on each refined mesh) (gates cavityRefineFO and
cavityRefineFO2 in
`tests/functionObjects/openfoam_validation.sh`); other function objects are
refused.

Meshes with non-hex cells (the prisms at a wedge axis, or any other
shape) are refined as v1912 refines them: only hex cells are split, the
others are protected (logged, and written to the cellSet
`constant/polyMesh/sets/protectedCells`), and a cell is not refined when
2:1 consistency would require splitting a protected neighbour. Wedge
meshes are refined in 3-D, as v1912 does (gates wedgeRefine and
prismRefine). v1912's wedge refinement is unstable with an unsteady
inlet; VelaCFD follows it to the blow-up.

Refined meshes are numbered as v1912 numbers them: new points (cell
centres by cell, edge midpoints by edge, face centres by face), new
cells, and the boundary faces of each patch (the part of a split face at
its first corner keeps the face's place, the other parts follow). The
`meshWave` wall distance depends on that numbering, so the turbulence
models that use it match v1912 on refined meshes, also in `interFoam`
(gate damBreakWithObstacle_kOmegaSST in
`tests/multiphase/openfoam_validation.sh`).

Decomposed runs (`-parallel`, `pimpleFoam` and the other refining
solvers) refine as v1912 does: each processor picks its refinement
candidates from its own cells (a point value is the mean over that
processor's cells only), the consistency and buffer layers are global,
children stay on their parent's processor, and processor patches keep
their mapped values until the field is next evaluated, as v1912 leaves
them (the momentum gradients, the coupled source of the vector solve and
the `ddtCorr` interpolation of the old velocity all see those stale
values). The case needs the processor addressing files from
`decomposePar` and the undecomposed `constant/polyMesh`. A decomposed
run restarts from the processor meshes written at the start time (by
OpenFOAM or Vela): they are assembled into one mesh, the refinement is
replayed onto it, and cells refined before the restart can be unrefined.
Cell, face and point zones follow the refinement as in serial runs and
are split between the processors as `decomposePar` splits them.
Each processor refines its own part of the mesh (as OpenFOAM's hexRef8
does), so host memory per processor follows its part: a 262k-cell cavity
refined to 2M cells on 4 processors needs about 2 GB per processor.
OpenFOAM 13/14 `refiner` cases follow the serial run instead: OpenFOAM's
refinement can take a processor face, an internal face of the whole
mesh, as the master of a refined cell's new faces, and it orders faces
and new points by the whole mesh's labels. So the face velocities
(`Uf`, `rhoUf`, `Uf.<phase>`) that the refiner re-interpolates on faces
made from a master face are those of the serial run. OpenFOAM's own
decomposed run picks the masters in each processor's face order, which
moves its velocity from its serial run's by 2.3e-4 m/s (0.1% of the
largest) in a heated-room fluid case with converged solvers; Vela's
decomposed run stays within 1.4e-5 m/s of the serial run there (the rest is
OpenFOAM's wall-function behaviour at the processor cut, which Vela
follows). Each processor keeps the
whole-mesh labels of its own cells (updated from the cells all
processors refine or remove) and refines in that order, so it still
holds only its own part, and the result is byte for byte the same as
refining the whole mesh, also with a mover (solid body, sixDoF or
rigid-body motion). Each processor writes its cells' whole-mesh labels
(`velaCellAddressing`) beside its mesh, so that a restart refines per
processor in the same order; a restart from processor meshes without
them (written by OpenFOAM, or by a run with `VELA_LOCAL_REFINER=0`)
refines the whole mesh. With non-conformal couples each processor also
numbers its faces and points as the whole mesh's refinement does (the
couples' stitch follows the whole mesh's face order), so a decomposed
rotatingCube refines per processor too (at 392k cells on 4 processors,
about 680 MB per processor instead of 1.1 GB). A restart with couples,
couples between regions (`nonConformalMappedWall`) and
`VELA_REFINER_SERIAL_ORDER=0` still refine the whole mesh on every
processor, which needs about 2.8 kB of host memory per cell of the whole
mesh on every processor; Vela warns once when that comes near the node's
memory shared by its processors. `VELA_LOCAL_REFINER=0` selects the
whole-mesh path for every case.
Once the topology has changed in a run, the whole mesh, empty zone files
and the hexRef8 data are written at every write time, on every processor
(v1912 and v2412), with OpenFOAM's list forms and `refinementHistory` (a
processor's: the clone of the whole mesh's history, compacted as
OpenFOAM writes it). The faces and new points of a refined processor
mesh are numbered differently from OpenFOAM's own processor meshes (the
cells, their order and positions are the same), so the `meshWave` wall
distance of a decomposed refined run is not v1912's numbering.
Gates cavityRefineParallel (3 processors, refinement and unrefinement),
cavityRefineParallelRestart, cavityRefineParallelFromVela,
cellZoneRefineParallel, prismRefineZonesParallel and
prismRefineZonesParallelRestart (1e-10, zone members compared).

Not yet (refused with `[dynamicMesh]`): cyclicACMI (v1912 itself stops with a floating-point exception mapping their fluxes),
a refined `constant/polyMesh` and `cyclic` patches in decomposed runs,
`correctFluxes` with a velocity field other than `none` (v1912 maps NaN into the flux), other turbulence models, other turbulence models or multi-component mixtures in `rhoPimpleFoam`, a refined `constant/polyMesh`
with `cyclic` patches, the function objects not listed above, and refinement in solvers other than
`pimpleFoam`, `interFoam` and `rhoPimpleFoam`.

## Point smoothing (OpenFOAM v2412)

`motionSolver displacementPointSmoothing` (OpenFOAM v2412) runs in
`moveDynamicMesh` and the solvers that move a mesh with a displacement
solver. Each step the point displacement is smoothed `nPointSmootherIter`
times on the geometry of the displaced points, the point conditions
applied after each pass:

- `pointSmoother laplacian`: a boundary point goes to the mean of the
  centres of its boundary faces, an internal point to the mean of the
  centres of its cells.
- `pointSmoother geometricElementTransform` (`transformationParameter`):
  each cell's points move towards their dual-cell centres plus the dual
  normal, rescaled to the cell's mean edge length; boundary points the
  same way within their faces.
- `relaxationFactors` with a `meshQuality` dictionary (snappyHexMesh's
  checks): the points of faces that fail the checks step down the list
  of factors (each factor the share of the new displacement against the
  previous step's points) until none fails or the last factor is reached.
- `moveInternalFaces false` moves the boundary points only.

Point patches: the mesh patches and the extra `meshPoint` patches of
`constant/polyMesh/pointMesh/boundary` (as v2412's `surfaceMeshExtract
-featureAngle` and `-extractZonePoints` write them). Point conditions:
`slip`, `fixedValue`, `uniformFixedValue`, `solidBodyMotionDisplacement`
(the motion of the patch's initial points), `zeroGradient`, `calculated`,
and the two that pull a mesh onto its geometry:

- `surfaceSlipDisplacement` with `projectMode nearest` and one
  `triSurfaceMesh` OBJ surface in `constant/triSurface`: each patch point
  goes to its nearest point on the surface (polygons are split into
  triangles from their first point, as v2412 reads them).
- `edgeSlipDisplacement` with an edgeMesh (`.eMesh`) in
  `constant/triSurface`: each point goes to its nearest point on the
  edges, the move limited to `|velocity| deltaT` a step.

Both project at the start of each step and again after every smoothing
pass (in patch order, so a feature-edge patch listed after the surface
patches has the last word on its points).

Gate v2412PointSmoothing (tests/solvers/v2412_point_smoothing_validation.sh):
the v2412 badMove tutorial (laplacian, relaxation), a coarser
faceZoneBlock (geometricElementTransform) and the pipe tutorial (surface
and edge slip, plus a variant where the edge velocity limit binds) on
stored v2412 meshes match the stored v2412 points to the last bit. The
v2412 bendJunction tutorial (five OBJ surfaces, feature edges, 10
laplacian passes) matches to the last bit too, but its 62,000-point mesh
is too big to store.

Not yet (refused with `[dynamicMesh]`): the equipotential and
laplacianConstraint smoothers, `surfaceSlipDisplacement` with
`fixedNormal`/`pointNormal`, `frozenPointsZone`, `scale`, STL or several
surfaces, `edgeSlipDisplacement` from an extendedFeatureEdgeMesh or with
`frozenPointsZone`, `pointAttraction` with this solver,
`multiDisplacement`, 2-D meshes and decomposed runs.

## Layer addition and removal

`pimpleFoam` and `compressibleInterDyMFoam` run `dynamicFvMesh dynamicMotionSolverTopoFvMesh` meshes
whose `polyMesh/meshModifiers` lists `layerAdditionRemoval` modifiers
(`faceZoneName`, `minLayerThickness`, `maxLayerThickness`,
`thicknessFromVolume false`, `active`), moved by `motionSolver
displacementLayeredMotion` (cellZone `regions` with `interpolationScheme
oneSided`, the zone boundaries `uniformFollow` a patch or `slip`), as in
the sphereDrop tutorial. As in OpenFOAM v1912:

- Each modifier checks the average thickness of the cell layer next to its
  faceZone (on the points at the start of the step) at every step but the
  first after a start: above `maxLayerThickness` and growing, a layer is
  split at 30% of its thickness (the new cells take the velocity and
  pressure of the cell they split from, the faces their fluxes); below
  `minLayerThickness` and shrinking, the layer is merged into the cells
  beyond it (volume-weighted values).
- Cells, faces and points are numbered as OpenFOAM numbers them, so the
  written meshes are the same files.
- Once the topology has changed, every write time gets the whole mesh,
  `points0` and `meshModifiers` with each modifier's `oldLayerThickness`;
  a restart reads them and may change the topology in its first step.
- On wedge meshes v1912 corrects the layered points with the wedge
  correction of the current points; Vela does the same.

Gate sphereDropLayers (tests/solvers/openfoam_validation.sh): the
sphereDrop mesh with a prescribed sphere motion in pimpleFoam (v1912
cannot run the tutorial's two-phase thermo), restarted from OpenFOAM's
0.0025 through a layer addition and a layer removal: identical meshes,
velocity within 2e-10.

Not yet (refused with `[dynamicMesh]`): other mesh modifiers,
`thicknessFromVolume true`, other motion solvers with
`dynamicMotionSolverTopoFvMesh`, decomposed runs, other
`displacementLayeredMotion` interpolation schemes and boundary
conditions, and solvers other than `pimpleFoam` and `compressibleInterDyMFoam`.

The compressibleInterDyMFoam sphereDrop tutorial runs as it is: its
`sixDoFRigidBodyDisplacement` sphere carries its body state across each
layer change (the rebuilt solver moves the body once per time step).
OpenFOAM v1912 cannot run this tutorial (its thermophysics fails in the
first step), so there is no reference to compare against; the layer
changes themselves are validated by sphereDropLayers above.

## Turbulence models

`constant/turbulenceProperties` (or `momentumTransport`) selects the model:
`simulationType laminar` (Stokes); `simulationType RAS` with `RASModel`
kEpsilon, buoyantKEpsilon (solvers with a density field), RNGkEpsilon, realizableKE, LaunderSharmaKE, v2f, kEpsilonPhitF, kOmega, kOmegaSST,
kOmegaSSTSAS, kOmegaSSTLM, SpalartAllmaras, the Reynolds-stress models
LRR and SSG, or the incompressible-only LamBremhorstKE, LienLeschziner,
ShihQuadraticKE, LienCubicKE, qZeta and kkLOmega; or
`simulationType LES` with `LESModel` Smagorinsky, WALE, kEqn, dynamicKEqn,
dynamicLagrangian, DeardorffDiffStress,
SpalartAllmarasDES, SpalartAllmarasDDES, SpalartAllmarasIDDES, kOmegaSSTDES,
kOmegaSSTDDES or kOmegaSSTIDDES. `<model>Coeffs`
overrides the coefficients. The model's fields are read from the start time
(`nut`, `k`, `epsilon`, `omega`, `nuTilda` or `R`) with their boundary
conditions and written at output times.

**kEpsilon** (`src/models/k_epsilon.cpp`) follows OpenFOAM v1912
`kEpsilon::correct()`: G = nut (grad(U) && dev(twoSymm(grad(U)))), the
epsilon equation, then the k equation, each relaxed, solved and bounded with
OpenFOAM's `bound()` (negative values replaced by the face-area average of
their neighbours), then nut = Cmu k^2/epsilon. Coefficients Cmu 0.09, C1 1.44,
C2 1.92, C3 0, sigmak 1, sigmaEps 1.3. Scheme names are OpenFOAM's
(`div(phi,k)`, `laplacian(DkEff,k)`, `laplacian(DepsilonEff,epsilon)`, ...).
In PIMPLE the final outer iteration uses the `kFinal`/`epsilonFinal` solver
and relaxation settings.

**kOmegaSST** (`src/models/k_omega_sst.cpp`) follows OpenFOAM v1912
`kOmegaSSTBase::correct()`: G and GbyNu0 from grad(U), the omega wall
function, CDkOmega = 2 alphaOmega2 (grad(k) & grad(omega))/omega, the
blending functions F1 and F2 (F3 with `F3 on`), the omega equation (with
GbyNu limited by c1/a1 betaStar omega max(a1 omega, b1 F2 sqrt(S2)) and the
cross-diffusion term as SuSp), then the k equation with Pk = min(G, c1
betaStar k omega), and nut = a1 k/max(a1 omega, b1 F2 sqrt(S2)).
Coefficients alphaK1 0.85, alphaK2 1, alphaOmega1 0.5, alphaOmega2 0.856,
gamma1 5/9, gamma2 0.44, beta1 0.075, beta2 0.0828, betaStar 0.09, a1 0.31,
b1 1, c1 10; `decayControl` with `kInf`/`omegaInf` is supported. As in
OpenFOAM, F1, F2, nut and the diffusivities DkEff and DomegaEff are evaluated
on boundary faces too (with the boundary gradients and wall distance), since
those values enter the face diffusivities at inlets and outlets.

**kOmegaSSTLM** (`src/models/k_omega_sst_lm.cpp`) follows OpenFOAM v1912
`kOmegaSSTLM` (Langtry-Menter gamma-ReThetat transition): before the SST
equations it solves the transport equations for the transition-onset
momentum-thickness Reynolds number `ReThetat` (with the free-stream ReThetat0
from Langtry and Menter's correlations, iterated per cell until the
pressure-gradient parameter changes by less than `lambdaErr`) and the intermittency `gammaInt`, then gammaIntEff =
max(gammaInt, gammaSep). The k production is multiplied by gammaIntEff, the
k destruction by min(max(gammaIntEff, 0.1), 1), and F1 is max(F1, F3) with F3
= exp(-(Ry/120)^8). Coefficients ca1 2, ca2 0.06, ce1 1, ce2 50, cThetat
0.03, sigmaThetat 2, lambdaErr 1e-6, deltaU 1e-5.

**realizableKE** (`src/models/realizable_ke.cpp`) follows OpenFOAM v1912
`realizableKE`: nut = Cmu k^2/epsilon with Cmu = 1/(A0 + As U* k/epsilon)
from the invariants of dev(symm(grad U)) and skew(grad U) (on cells and
boundary faces), the epsilon equation with production C1 |S| epsilon, C1 =
max(eta/(5 + eta), 0.43), and destruction C2 epsilon^2/(k + sqrt(nu
epsilon)), and the k equation of kEpsilon. Coefficients A0 4, C2 1.9, sigmak
1, sigmaEps 1.2. It uses the k-epsilon wall functions.

**LaunderSharmaKE** (`src/models/launder_sharma_ke.cpp`) follows OpenFOAM
v1912 `LaunderSharmaKE`, a low-Reynolds k-epsilon for walls with k and
epsilon fixed at (near) zero and nutLowReWallFunction: nut = Cmu fMu
k^2/epsilon with fMu = exp(-3.4/(1 + Ret/50)^2), Ret = k^2/(nu epsilon); the
epsilon destruction is damped by f2 = 1 - 0.3 exp(-min(Ret^2, 50)) and gains
the source E = 2 nu nut |grad grad U|^2 (the sum over the components of U,
OpenFOAM `fvc::magSqrGradGrad`); the k destruction gains D = 2 nu |grad
sqrt(k)|^2. kEpsilon coefficients.

**LamBremhorstKE** and **LienLeschziner** (`src/models/low_re_k_epsilon.cpp`)
follow OpenFOAM v1912's incompressible low-Reynolds k-epsilon models, damped
with the wall distance y (meshWave, as for kOmegaSST). LamBremhorstKE: fMu
= (1 - exp(-0.0165 Ry))^2 (1 + 20.5/Rt) with Ry = sqrt(k) y/nu and Rt =
k^2/(nu epsilon), f1 = 1 + (0.05/fMu)^3 on the epsilon production and f2 =
1 - exp(-Rt^2) on its destruction; k diffuses with nut + nu and the epsilon
constant is read as `alphaEps`. LienLeschziner: fMu = (1 - exp(-Anu
y*))/(1 - exp(-Aeps y*)) with y* = sqrt(k) y/nu, f2 = 1 - 0.3 exp(-Rt^2) and
the extra epsilon source E = Ceps2 Cmu^0.75 f2 sqrt(k) epsilon/le exp(-AE
y*^2), le = kappa y (1 - exp(-Aeps y*)). Like the other models of OpenFOAM's
incompressible library, production is nut (twoSymm(grad U) && grad U)
without the dev and div(U) terms, and they are refused in compressible
cases.

**ShihQuadraticKE** and **LienCubicKE** (`src/models/nonlinear_k_epsilon.cpp`)
are OpenFOAM's nonlinear eddy-viscosity k-epsilon models. With S =
symm(grad U), W = skew(grad U), sBar and wBar the strain and rotation rates
scaled by sqrt(2) k/epsilon and Cmu = (2/3)/(Cmu1 + sBar + Cmu2 wBar), the
nonlinear stress is k (k/epsilon)^2/(Cbeta + sBar^3) (Cbeta1 dev(S.S) +
Cbeta2 twoSymm(S.W) + Cbeta3 dev(symm(W.W))); LienCubicKE adds the cubic
terms -(Cmu k/epsilon)^3 ((Cgamma1 |S|^2 - Cgamma2 |W|^2) S + Cgamma4
twoSymm((S.S).W)), scales everything with the wall damping fMu and uses the
LienLeschziner epsilon equation. The nonlinear stress lowers the production
G and adds `fvc::div(nonlinearStress)` to the momentum equation, so cases
need `div(nonlinearStress) Gauss linear` in `divSchemes` (as OpenFOAM does).

**qZeta** (`src/models/q_zeta.cpp`) transports q = sqrt(k) and zeta =
epsilon/(2q) (Gibson & Dafa'Alla), with the `anisotropic` switch of
OpenFOAM. As in OpenFOAM, q and zeta are built from the k and epsilon files
and take their patch types (inletOutlet with inletValue 0); fixedValue,
zeroGradient, inletOutlet and the constraint types work. q and zeta are
written along with k and epsilon.

**kkLOmega** (`src/models/kkl_omega.cpp`) is the k-kl-omega transition model
of Walters & Cokljat: turbulent and laminar kinetic energy (kt, kl) and
omega, with bypass and natural transition terms that move energy from kl
to kt. As in OpenFOAM, the model does not evaluate nut on start (the nut
file is used for the first iteration) and kt, kl are zero on walls (wall
functions are refused).

**v2f** (`src/models/v2f.cpp`) follows OpenFOAM v1912 `v2f` (Lien &
Kalitzin 2001): k, epsilon, the wall-normal stress v2 and the elliptic
relaxation function f (a steady Helmholtz equation, `laplacian(f)` scheme),
time scale Ts = max(k/epsilon, 6 sqrt(nu/epsilon)), length scale CL max(k^1.5/
epsilon, Ceta (nu^3/epsilon)^0.25), Ceps1 = 1.4 (1 + 0.05 min(sqrt(k/v2), 100))
and nut = min(CmuKEps k^2/epsilon, Cmu v2 Ts). Wall conditions
epsilonWallFunction, `v2WallFunction` (Cv2 0.193, Bv2 -0.94) and
`fWallFunction`. Coefficients Cmu 0.22, CmuKEps 0.09, C1 1.4, C2 0.3, CL 0.23,
Ceta 70, Ceps2 1.9, Ceps3 -0.33, sigmaK 1, sigmaEps 1.3.

**kEpsilonPhitF** (`src/models/k_epsilon_phit_f.cpp`) follows OpenFOAM
v1912 `kEpsilonPhitF` (Laurence, Uribe & Utyuzhnikov 2004): k, epsilon, the
normalised wall-normal velocity scale phit = v2/k and the elliptic
relaxation function f, with the time scale T = max(k/epsilon, CT
sqrt(nu/epsilon)) kept between iterations and nut = Cmu phit k T. As in
OpenFOAM, T starts at zero, so nut is zero (apart from the wall functions)
until the first turbulence update. `fWallFunction` sets f = 0. `includeNu`
(default true) adds nu to DphitEff. Coefficients Cmu 0.22, Ceps1a 1.4, Ceps1b
1, Ceps1c 0.05, Ceps2 1.9, Cf1 1.4, Cf2 0.3, CL 0.25, Ceta 110, CT 6, sigmaK 1,
sigmaEps 1.3, sigmaPhit 1.

**RNGkEpsilon** (`src/models/k_epsilon.cpp`) follows OpenFOAM v1912
`RNGkEpsilon`: the kEpsilon equations with the epsilon production
(C1 - R) GbyNu Cmu k, GbyNu = grad U && dev(twoSymm(grad U)), R =
eta (1 - eta/eta0)/(1 + beta eta^3) and eta = sqrt(|GbyNu|) k/epsilon.
Coefficients Cmu 0.0845, C1 1.42, C2 1.68, C3 0, sigmak and sigmaEps
0.71942, eta0 4.38, beta 0.012. It uses the k-epsilon wall functions.

**buoyantKEpsilon** (`src/models/k_epsilon.cpp`) follows OpenFOAM v1912
`buoyantKEpsilon`, for solvers with a density field (driftFluxFoam, the compressible and buoyant solvers): the
kEpsilon equations with the buoyancy coefficient Gcoef = Cg Cmu k (g &
grad(rho))/(epsilon + epsilonMin) as an implicit-or-explicit source
(`SuSp`), -Gcoef in the k equation and -C1 tanh(|v|/|u|) Gcoef in the
epsilon equation, v the velocity along gravity and u the rest. Cg defaults to
1 (the dahl tutorial sets 0.85); the other coefficients are kEpsilon's.

**kOmegaSSTSAS** (`src/models/k_omega_sst_sas.cpp`) follows OpenFOAM v1912
`kOmegaSSTSAS`: kOmegaSST plus the explicit omega source Qsas =
min(max(zeta2 kappa S2 (L/Lvk)^2 - (2C/sigmaPhi) k max(|grad omega|^2/omega^2,
|grad k|^2/k^2), 0), omega/(0.1 deltaT)) with L = sqrt(k)/(betaStar^0.25
omega) and Lvk = max(kappa sqrt(S2)/|laplacian(U)|, Cs sqrt(kappa zeta2/(beta/
betaStar - gamma)) delta). The LES delta is set in `kOmegaSSTSASCoeffs`
(`delta` and `<delta>Coeffs`). Coefficients Cs 0.11, kappa 0.41, zeta2 3.51,
sigmaPhi 2/3, C 2.

**kOmega** (`src/models/k_omega_sst.cpp`) follows OpenFOAM v1912 `kOmega`
(Wilcox 1998): nut = k/omega, the omega equation with production gamma
GbyNu and destruction beta omega, and the k equation with destruction
betaStar omega. Coefficients betaStar 0.09, beta 0.072, gamma 0.52, alphaK
and alphaOmega 0.5. It uses the omegaWallFunction and nut wall functions of
kOmegaSST.

**SpalartAllmaras** (`src/models/spalart_allmaras.cpp`) follows OpenFOAM
v1912 `SpalartAllmaras` (no ft2 term): the nuTilda equation with production
Cb1 Stilda nuTilda, Stilda = max(Omega + fv2 nuTilda/(kappa y)^2, Cs Omega),
the explicit Cb2/sigmaNut |grad nuTilda|^2 term and destruction Cw1 fw
(nuTilda/y)^2 (implicit), bounded at 0; nut = nuTilda fv1. Coefficients
sigmaNut 0.66666, kappa 0.41, Cb1 0.1355, Cb2 0.622, Cw2 0.3, Cw3 2, Cv1
7.1, Cs 0.3. The model defines no k, so `nutkWallFunction` gives nut_w = 0, as
in OpenFOAM; use `nutUSpaldingWallFunction` or `nutLowReWallFunction`.

**LRR and SSG** (`src/models/reynolds_stress.cpp`) follow OpenFOAM v1912
`ReynoldsStress`, `LRR` (Launder, Reece and Rodi) and `SSG` (Speziale, Sarkar
and Gatski). The Reynolds stress R (`volSymmTensorField`, read from the start
time with `kqRWallFunction` on walls) and epsilon are solved; k = tr(R)/2 is
written. Production P = -twoSymm(R & grad U), G = |tr P|/2; epsilon has
the source Ceps1 G epsilon/k, destruction Ceps2 epsilon/k and the anisotropic
diffusivity Ceps (k/epsilon) R + nu I (tensor `gaussLaplacian`: the
face-normal part implicit, the tangential part explicit), with
`epsilonWallFunction`. P is limited by G in wall cells, the R equation uses
the diffusivity Cs (k/epsilon) R + nu I, and LRR adds the Gibson-Launder wall
reflection (`wallReflection`, default on, with the wall distance and
normals). After the solve the normal stresses are bounded at kMin, nut =
Cmu k^2/epsilon with the nut wall functions, and R on walls is set to
-2 nut_w dev(symm(n snGrad U)). The momentum equation gets laplacian(nut, U)
+ div(R) - div(nu dev2(T(grad U))) explicitly and -laplacian(nuEff, U)
implicitly; `divSchemes` `div(R)` and `div((nu*dev2(T(grad(U)))))` must be
`Gauss linear`. A `couplingFactor` cf (0 to 1) moves cf nut grad U from the
explicit laplacian into the divergence term (`div(devRhoReff)`). LRR coefficients Cmu 0.09,
C1 1.8, C2 0.6, Ceps1 1.44, Ceps2 1.92, Cs 0.25, Ceps 0.15, kappa 0.41,
Cref1 0.5, Cref2 0.3; SSG Cmu 0.09, C1 3.4, C1s 1.8, C2 4.2, C3 0.8, C3s
1.3, C4 1.25, C5 0.4, Ceps1 1.44, Ceps2 1.92, Cs 0.25, Ceps 0.15.
Limited schemes (`limitedLinear`, ...) limit R on tr(R), as OpenFOAM's
`limitFuncs::magSqr` does for tensors. VelaCFD's `smoothSolver` uses
multi-colour Gauss-Seidel: on an R matrix that is not diagonally dominant
(limited convection without relaxation in a transient run) it can diverge
where OpenFOAM's sequential sweep still converges; use relaxation or
upwind for R there.

**LES** (`src/models/les.cpp`) follows OpenFOAM v1912 `LESeddyViscosity`
(Ce 1.048) and its models:

- `Smagorinsky`: k from the equilibrium of the subgrid k equation, k =
  ((-b + sqrt(b^2 + 4ac))/(2a))^2 with a = Ce/delta, b = 2/3 tr(D), c = 2 Ck
  delta (dev(D) && D), D = symm(grad U); nut = Ck delta sqrt(k), Ck 0.094.
- `WALE`: k from the traceless symmetric part of the squared velocity
  gradient, Ck 0.094, Cw 0.325.
- `kEqn`: the subgrid k equation with production G, dissipation Ce
  k^1.5/delta and diffusivity nut + nu; nut = Ck sqrt(k) delta.
- `dynamicKEqn`: kEqn with Ck and Ce computed in every cell and time step
  from the resolved field (Kim and Menon): KK = (filter(|U|^2) -
  |filter(U)|^2)/2, Ck from LL = dev(filter(UU) - filter(U)filter(U)) and
  MM = -2 delta sqrt(KK) filter(D), Ce from the filtered dissipation, both
  clipped at 0. The test filter is `filter simple` (the face-area weighted
  mean of the face values over the cell's faces) or `filter laplace` (f +
  laplacian(V^(2/3)/widthCoeff, f), with `widthCoeff` in `laplaceCoeffs` or
  the model's coefficients; the coefficient is zero on boundary faces).
  `anisotropic` is refused (in OpenFOAM v1912 its coefficient is infinite
  in the empty direction of 2D meshes), as are meshes with coupled patches.
  The outer filtering of Ck and Ce is always simple, as in OpenFOAM. The
  laplace filter is an explicit diffusion step, so a small widthCoeff can
  make it unstable (OpenFOAM's pitzDaily LES blows up within 4 steps with
  widthCoeff 2). The
  filters run as cell gathers on the device; their boundary values follow
  OpenFOAM's (see the source for the rule), which matters next to walls and
  inlets.
- `dynamicLagrangian` (Meneveau, Lund and Cabot): flm and fmm, read from the
  start time, are Lagrangian averages of L && M and M && M, transported by
  ddt + div(phi) with relaxation rate (flm fmm)^(1/8)/(theta delta), theta
  1.5; flm is bounded at 0. nut = flm/fmm delta^2 |dev(symm(grad U))|.
  Same filter support as dynamicKEqn.
- `DeardorffDiffStress` (Reynolds-stress LES, `src/models/reynolds_stress.cpp`):
  the subgrid stress R (read from the start time) is transported with
  diffusivity nu I + Cs (k/epsilon) R, return to isotropy Cm sqrt(k)/delta,
  production P + 4/5 k symm(grad U) and dissipation (2/3)(1 - Cm/Ce) epsilon
  I, with k = tr(R)/2 and epsilon = Ce k^1.5/delta; nut = Ck sqrt(k) delta.
  The momentum stress term is that of LRR and SSG. Coefficients Ck 0.094,
  Cm 4.13, Ce 1.05, Cs 0.25.

The filter width `delta` is a property of the mesh, computed once on the
host: `cubeRootVol` (deltaCoeff V^(1/3); on 2-D meshes deltaCoeff sqrt(V/
thickness), with the thickness the mesh span in the empty direction),
`maxDeltaxyz` (deltaCoeff, default 2, times the largest distance from the cell
centre to the plane of one of its faces) and `Prandtl` (min of a geometric
delta and kappa/Cdelta y) and `IDDESDelta` (min(max(Cw y, Cw hmax,
the largest distance between two of the cell's face centres along the
nearest wall's normal), hmax), Cw 0.15, hmax a geometric delta given by
`hmax`, maxDeltaxyz by default; maxDeltaxyzCubeRoot too), `maxDeltaxyzCubeRoot` (the larger of
maxDeltaxyz and cubeRootVol), `smooth` (the geometric delta of
`smoothCoeffs`, raised by OpenFOAM's face-cell wave so that neighbouring
cells differ by at most `maxDeltaRatio`; refused on meshes with cyclic or
processor patches) and `vanDriest` (min(geometric delta, kappa/Cdelta (1 -
exp(-y/(y* Aplus))) y), Aplus 26, Cdelta 0.158, with y and the nearest wall's
y* = nu/sqrt((nu + nut) |snGrad U|) from a wall-distance wave that stops at
y+ = 500). vanDriest depends on the flow: it starts as the geometric delta
and is recomputed on the host at the start of the model update every
`calcInterval` time steps, as in OpenFOAM, for the LES and the DES/DDES models (IDDES needs IDDESDelta). As in OpenFOAM, delta is 0 on boundary faces, so nut is 0 there
before the nut boundary conditions are evaluated.

**DES** (`src/models/des.cpp`) follows OpenFOAM v1912 `SpalartAllmarasDES`/
`DDES` (with the ft2 term and the low-Reynolds-number correction psi, on by
default; the DES length scale min(psi CDES delta, y), or for DDES y - fd
max(y - psi CDES delta, 0) with fd = 1 - tanh((Cd1 rd)^Cd2)) and
`kOmegaSSTDES`/`DDES` (k dissipation sqrt(k)/dTilda with dTilda = min(CDES
delta, sqrt(k)/(betaStar omega)), CDES blended between CDESkom 0.82 and
CDESkeps 0.60 by F1, the DDES delay with Cd1 20 and Cd2 3, and no GbyNu
limiter). `SpalartAllmarasIDDES` and `kOmegaSSTIDDES` use the IDDES length
scale of Shur et al. (2008), max(fdTilda (1 + fe) lRAS + (1 - fdTilda) lLES,
SMALL) with fdTilda = max(1 - fdt, fB), alpha = max(0.25 - y/hmax, -5) and
the elevating function fe (coefficients Cdt1 8, Cdt2 3, Cl 3.55, Ct 1.63
for SA; Cdt1 20, Cdt2 3, Cl 5, Ct 1.87 for SST); they require `delta
IDDESDelta`. They are selected with `simulationType LES` and use the LES
delta.

The wall distance y for kOmegaSST, SpalartAllmaras, Prandtl and DES is OpenFOAM's `wallDist` with the
`meshWave` method (`fvSchemes` `wallDist { method meshWave; }`; meshWave is
assumed when the entry is missing): a face-cell
wave of the nearest wall-face centre with OpenFOAM's update order and 1%
propagation tolerance, then (`correctWalls`, default on) exact distances for
the cells that share a face or a point with a wall. The wave also carries
the unit normal of the nearest wall face (OpenFOAM `wallDist` `n`, used by
IDDESDelta). It is computed once on the host.

`method advectionDiffusion` (with `advectionDiffusionCoeffs { method
meshWave; tolerance; maxIter; epsilon; }`, defaults 1e-3, 10 and 0.1) starts
from the meshWave distance and then solves v1912's Eikonal-like equation
`div(yPhi,y) - Sp(div(yPhi),y) - epsilon y laplacian(y) = 1` on the field
`yWall` (walls fixed, other patches zero gradient, relaxed with the
`yWall` equation factor), with yPhi the face flux of the normalised
gradient, until the initial residual drops below `tolerance` or after
`maxIter` iterations; the result is limited to SMALL. Other methods are
rejected.

Across a `cyclicAMI` the wave deliberately differs from OpenFOAM v1912:
each AMI face takes the nearest wall point of the neighbour faces it
overlaps, moved to its side as a point (the periodic image). OpenFOAM
shifts the points by the face centres instead, which is only exact when
faces match one to one, and on the refined pipeCyclic tutorial its y is off
by up to 0.29 m in a 0.5 m pipe (VelaCFD's matches the true distance to
the wall-face centres to 1e-12). Models that use y next to an AMI (k-omega
SST, Spalart-Allmaras, DES) therefore differ from OpenFOAM there.

## Maxwell viscoelastic model

`simulationType laminar; laminar { laminarModel Maxwell; MaxwellCoeffs {
nuM ...; lambda ...; } }` (OpenFOAM's laminarModels::Maxwell, incompressible
solvers): the polymer stress `sigma` (read from the start time, written
with the fields) is transported by

    ddt(sigma) + div(phi, sigma) + sigma/lambda
        = twoSymm(sigma & grad(U)) - (nuM/lambda) twoSymm(grad(U))

after each pressure correction (relaxed and solved with the `sigma` solver
settings), and the momentum equation gets div(nuM grad(U)) + div(sigma) -
div(nu dev2(T(grad(U)))) - laplacian(nu + nuM, U): the polymer viscosity is
implicit for stability and cancelled explicitly. The three div terms must
be `Gauss linear`; compressible solvers refuse the model.

## Generalised-Newtonian viscosity

`transportModel` in `constant/transportProperties` may be a strain-rate
dependent model of OpenFOAM v1912 (`src/models/viscosity.cpp`):
`CrossPowerLaw`, `BirdCarreau` (`a` defaults to 2), `HerschelBulkley`,
`powerLaw` or `Casson`, with coefficients in `<model>Coeffs`, or
`Arrhenius<model>` (`ArrheniusNewtonian`, `ArrheniusBirdCarreau`, ...;
`Arrhenius<model>Coeffs`: `alpha`, `Talpha`, `field` (default T)), which
multiplies nu by `exp(-alpha (T - Talpha))` whenever the temperature field
exists (for example one transported by the `energyTransport` function
object). As in v1912, `ArrheniusNewtonian` applies the factor to the
previous nu at every correction, so it compounds. nu is a field,
evaluated on cells and boundary faces from the strain rate sqrt(2)
|symm(grad U)| at start-up and after each pressure correction (where
OpenFOAM calls `laminarTransport.correct()`), and is used as nuEff by the
laminar model and in nuEff = nut + nu by the RAS and LES models, whose
equations, wall functions and van Driest delta read it on cells and wall
faces as OpenFOAM's `nu()` field; yPlus, wallShearStress and scalarTransport
use the field too. As v1912's viscosity models (other than Newtonian and
ArrheniusNewtonian) do, incompressible solvers write `nu` at write times.
Not implemented with a generalised-Newtonian fluid (and refused by name):
kOmegaSSTLM and DarcyForchheimer porosity. The
TJunctionArrheniusBirdCarreauTransport tutorial itself (fixed time step,
2 steps; the case amplifies round-off about 1000x per step) matches v1912
to 2e-9, `nu` to 1e-11.

Wall functions (`src/models/wall_functions.cpp`, kernels in
`k_epsilon.cpp` and `k_omega_sst.cpp`):

- `nutkWallFunction`: nut_w = nu (y+ kappa / ln(E y+) - 1) for
  y+ = Cmu^0.25 y sqrt(k)/nu above yPlusLam (11.53), else 0.
- `epsilonWallFunction`: in each wall cell epsilon = Cmu^0.75 k^1.5/(kappa y)
  and G = (nut_w + nu) |snGrad(U)| Cmu^0.25 sqrt(k)/(kappa y), averaged over
  the cell's wall faces; the cell values are then fixed in the epsilon
  equation (`FvMatrix::setValues`) and copied to the wall faces.
  With `lowReCorrection on` (default off), a face whose y+ is below
  yPlusLam contributes epsilon = 2 k nu/y^2 and no production instead.
- `omegaWallFunction`: in each wall cell omega = sqrt(omegaVis^2 +
  omegaLog^2) with omegaVis = 6 nu/(beta1 y^2) and omegaLog =
  sqrt(k)/(Cmu^0.25 kappa y) (`blended`, OpenFOAM's default; with `blended
  false`, omegaLog above yPlusLam and omegaVis below it), and G as for
  epsilon, averaged over the cell's wall faces and fixed in the omega
  equation.
- `kqRWallFunction`: zero gradient.
- y is OpenFOAM's `nearWallDist`: the distance from the cell centre to the
  nearest face of the same wall patch that shares a point with the wall face,
  computed once on the host.

- `nutUBlendedWallFunction` (either model): u_tau from the blend
  (u_tau,vis^n + u_tau,log^n)^(1/n) of the viscous and log-law values (n 4 by
  default), iterated (at most 10 times, to 0.1%) from the previous wall nut,
  then nut_w = max(0, u_tau^2/|snGrad(U)| - nu). It depends only on U, not on
  k.

- `nutUSpaldingWallFunction`: u_tau from Spalding's law, by Newton
  iteration (at most `maxIter`, default 10, to a 1% change) from the previous
  wall nut, then nut_w = max(0, u_tau^2/|snGrad(U)| - nu). Only the default
  `tolerance` 0.01 is accepted.
- `nutLowReWallFunction`: nut_w = 0.
- `nutkRoughWallFunction`: the k-based log law with E divided by the
  roughness function of Ks+ = u* Ks/nu (per-face `Ks` and `Cs`; none below
  Ks+ 2.25, the transitional fit up to 90, 1 + Cs Ks+ above), log argument
  at least 1.0001, and nut_w limited to [0.5, 2] times max(previous wall
  nut, nu).
- `nutkAtmRoughWallFunction`: the k-based law for a surface of roughness
  height `z0` (per face): nut_w = nu (y+ kappa/log(max((y + z0)/z0,
  1.0001)) - 1), without limits.
- `nutUWallFunction`: y+ from the cell velocity by fixed-point iteration of
  the log law from yPlusLam (at most 10 times, to 1%), nut_w = nu (y+
  kappa/log(E y+) - 1) above yPlusLam, else 0.
- `nutURoughWallFunction`: the same iteration with the roughness term of
  `roughnessHeight`, `roughnessConstant` and `roughnessFactor` (`maxIter`
  10, `tolerance` 1e-4 by default; a zero height is the smooth law), nut_w
  = nu (y+^2/Re_y - 1) above yPlusLam.
- `nutTabulatedWallFunction`: u+ interpolated from the
  `constant/<uPlusTable>` table of Re_y = |U_p| y/nu (OpenFOAM's
  uniformInterpolationTable, as written by `wallFunctionTable`: `data`,
  `x0`, `dx`, `log10`, `bound`), nut_w = max(0, (|U_p|/u+)^2/|snGrad(U)| -
  nu). A value outside an unbounded table stops the run, as in OpenFOAM.

- `kLowReWallFunction` (k): with u_tau = Cmu^0.25 sqrt(k_P) and y+ = u_tau
  y/nu, k_w = u_tau^2 (Ck/kappa log(y+) + Bk) above yPlusLam and u_tau^2
  2400/Ceps2^2 (1/(y+ + C)^2 + 2 y+/C^3 - 1/C^2) below it, at least SMALL
  (`Ceps2` 1.9, `Ck` -0.416, `Bk` 8.366, `C` 11 by default). As in
  OpenFOAM, it is evaluated from the cell k when the k equation is
  assembled and kept through the solve. The patch needs a nut wall
  function.

The `yPlus` function object uses each law's own y+. Other nut, k, epsilon
and omega wall functions and wall-function
coefficients other than Cmu 0.09, kappa 0.41, E 9.8 are rejected with an
error.

## porousSimpleFoam

simpleFoam with the porosity zones of `constant/porosityProperties` (each a
sub-dictionary with `type` DarcyForchheimer, fixedCoeff or powerLaw,
`cellZone`, the model coefficients and an optional `coordinateSystem`, as
`explicitPorositySource` reads them, see [fv-options.md](fv-options.md)).
As OpenFOAM v1912, the resistance is added to the momentum matrix after its
relaxation, the momentum predictor is always solved and SIMPLEC
(`consistent`) is not used.

With `SIMPLE/nUCorrectors` > 0 the porosity is pressure-implicit, as v1912:
the resistance tensor of each zone is added to the tensorial diagonal
TU = I A of the relaxed matrix, and instead of a momentum solve the velocity
is updated `nUCorrectors` times as U = inv(TU) & (H - grad(p)). The pressure
equation is `laplacian(trTU, p) == div(phiHbyA)` with the anisotropic
diffusivity trTU = inv(TU) (scheme name `laplacian(rAU,p)`, as the explicit
treatment's), HbyA = trTU & H, and the momentum corrector
U = HbyA - (trTU & grad(p)). The boundary values of trTU are inv(I A) of
the face cells, without the resistance. Meshes with coupled patches (cyclic,
processor) and `fixedFluxPressure` are refused in this mode.

Validation: the angledDuct tutorial (a DarcyForchheimer zone at 45 degrees,
k-epsilon) matches v1912 after 10 iterations: explicit to 5e-10, implicit to
1e-11, and implicit with an axis-aligned zone and a Forchheimer term to 1e-11.
The rotated implicit case needs `VELA_EMULATE_V1912_ALIASING=1`: the Debian
v1912 build's aliased `tensor & tmp<vector>` product (see nonNewtonianIcoFoam)
changes the odd porous cells there; Vela computes the correct product
otherwise.

## Single rotating frame: SRFSimpleFoam and SRFPimpleFoam

The solved velocity is `Urel`, relative to the frame of
`constant/SRFProperties` (`SRFModel rpm`, `origin`, `axis`,
`rpmCoeffs/rpm`; omega = axis 2 pi rpm/60). The momentum equation adds the
Coriolis and centrifugal forces, `2 omega ^ Urel + omega ^ (omega ^ (C -
origin))`, and its scheme names use `Urel` (`div(phi,Urel)`,
`div((nuEff*dev2(T(grad(Urel)))))`, ...). The absolute velocity `U = Urel +
omega ^ r` (r measured from the axis) is updated after each pressure
correction and written; the turbulence model sees `U`. As OpenFOAM v1912's
solvers, `HbyA` is a copy of `Urel` with its boundary conditions (no
`constrainHbyA`), SRFPimpleFoam always solves the momentum predictor, and
SRFSimpleFoam supports SIMPLEC (`consistent`). MRF zones and fvOptions are
not combined with SRF.

Boundary conditions:

- `SRFVelocity`: `inletValue`, minus the frame velocity at the face centres
  unless `relative yes`. Until its first update the patch holds the file's
  `value`, which the initial flux and turbulence fields see (as OpenFOAM).
- `SRFFreestreamVelocity`: an inletOutlet condition with refValue `UInf`
  (rotated by omega t in transient runs) minus the frame velocity, and
  valueFraction `1 - pos0(refValue & Sf)`.
- `SRFWallVelocity`: minus the frame velocity at the face centres, without
  its component normal to the face.

Validation: the mixer tutorial (SRFSimpleFoam, cyclic 60-degree sector, 5000
rpm, kOmegaSST, SIMPLEC) matches v1912 to 1e-11 after 20 iterations; the
rotor2D tutorial (SRFPimpleFoam, 60 rpm, k-epsilon, SRFFreestreamVelocity)
to 2e-12 after 20 steps.

## adjointShapeOptimizationFoam

As OpenFOAM v1912's solver, each SIMPLE iteration

1. relaxes the porosity towards the sensitivity: `alpha += r (min(max(alpha +
   lambda (Ua & U), 0), alphaMax) - alpha)` with `r` the field relaxation
   factor of `alpha`, and `alpha = 0` in the cells next to the patch
   `inlet`;
2. runs the primal SIMPLE corrector with the blockage `Sp(alpha, U)` (the
   predictor is always solved, no SIMPLEC);
3. runs the adjoint corrector on `Ua`, `pa` and `phia`: `div(-phi,Ua) -
   (grad(Ua) & U) + divDevReff(Ua) + Sp(alpha, Ua) == -grad(pa)` (the
   transposed convection is zero next to `inlet`), with `HbyAa` a copy of
   `Ua` and its own `pa` relaxation;
4. corrects the turbulence model (on `U`).

`lambda` and `alphaMax` come from `transportProperties`; `alpha` is read
from the start time if present, else `lambda max(Ua & U, 0)`. The outlet
conditions `adjointOutletPressure` (`(phia/|Sf| - 1) phi/|Sf| + U & Ua`) and
`adjointOutletVelocity` (`phia Sf/|Sf|^2 + (U - n |n & U|)/(|n & U| +
SMALL)`) are supported. A `pa` that needs a reference level is refused.

Validation: the pitzDaily tutorial (k-epsilon) matches v1912 to 2e-10 after
10 iterations.

## adjointOptimisationFoam

A port of OpenFOAM v1912's continuous adjoint library, driven by
`system/optimisationDict`. A `singleRun` optimisation has no design
update: one primal and one adjoint solve followed by the sensitivity map.
Per adjoint solver (`adjointSimple`):

1. the primal `simple` solver runs until the `residualControl` of
   `solutionControls` is met or `nIters` iterations have passed (the end
   time becomes start + `nIters`, as in v1912), printing the objective each
   iteration;
2. the adjoint SIMPLE corrector solves `div(-phi,Ua) - laplacian(nuEff,Ua)
   - div(nuEff dev(T(grad(Ua))))` plus the adjoint transpose convection
   (`ATCModel standard`, or `cancel`) with the `adjointInletVelocity`,
   `adjointWallVelocity`, `adjointOutletVelocity`, `adjointOutletPressure`,
   `adjointFarFieldVelocity` and `adjointFarFieldPressure` conditions (the
   far-field ones switch between inflow and outflow treatment with the sign
   of the primal flux); the objective's boundary derivatives are frozen at
   the converged primal;
3. the `surfacePoints` sensitivities solve the adjoint eikonal equation
   `da` (turbulent runs with `includeDistance`, the default) and the
   adjoint mesh movement `ma`, and write `pointSensNormal<adjointSolver>ESI`
   (plus `pointSensVec` and `pointSensNormalVec` with
   `writeAllSurfaceFiles`), `ma` and `da`;
4. the `volumetricBSplines` (surface-integral, also `ESI` forms) and
   `volumetricBSplinesFI` (field-integral) sensitivity types give the
   derivatives with respect to the control points of the morphing boxes of
   `constant/dynamicMeshDict` (`volumetricBSplinesMotionSolverCoeffs`,
   cartesian boxes, inline or `fromFile` control points, the v1912 rules
   for active control points and confined movement). The parametric
   coordinates of the mesh points inside each box come from v1912's Newton
   inversion (or `0/parametricCoordinates<box>`) and are written as
   `parametricCoordinates<box>`; the control points go to
   `optimisation/controlPoints/<box>cpsBsplines<time>.csv` and
   `constant/controlPoints/`, and the derivatives to
   `optimisation/<type>Derivatives/<type><solver><time>` in v1912's
   format. `sensitivityType multiple` runs several types (`sensTypes`)
   from one adjoint solution, each with its own options.

With a Spalart-Allmaras primal (`adjointRASModel adjointSpalartAllmaras` in
`constant/adjointRASProperties`) the adjoint step also solves `nuaTilda`
after the adjoint pressure, with v1912's `adjointMeanFlowSource` in the `Ua`
equation, the nuaTilda boundary source in the adjoint velocity and pressure
conditions (one iteration late, as in v1912), the `adjointOutletNuaTilda`
and `adjointFarFieldNuaTilda` conditions and the turbulence terms of the
sensitivities (the field-integral term, the wall-shape term and the
distance sensitivities through `da`). On `nutUSpaldingWallFunction` walls
the adjoint wall velocity takes its tangential part from the cell
(`Uap_t = (Ua_c & t) t`) and the wall-function terms enter the `Ua`
matrix source (`kappa` and `E` from the `Ua` patch, default 0.41 and 9.8)
and the distance sensitivities (0.41 and 9.8 fixed, as in v1912).

A primal solver can have several laminar adjoint solvers (each with its
own objectives; `useSolverNameForFields true` names their fields
`Ua<solver>`, `pa<solver>`, `phia<solver>`, read from that
file if present and from `Ua`, `pa` otherwise; `ma` keeps its name, and
with several solvers the last one's is written, as in v1912). As in v1912
each adjoint solve continues the time count after the previous one, and
each solver writes its own sensitivities.

Multi-point runs have several primal solvers, one per operating point,
each with its adjoint manager (`primalSolver`, `operatingPointWeight`).
With `useSolverNameForFields true` a primal solver's fields are
`U<solver>`, `p<solver>`, `phi<solver>` and its model's `nuTilda<solver>`,
`nut<solver>`, read from those files if present and from the base files
otherwise (the tutorials give the second operating point its own
`0/Up2`); zero `nuTilda` and `nut` files are written for continuation, as
in v1912. The primal solvers run one after the other, then the adjoint
solvers; each adjoint Spalart-Allmaras model works on its own primal
solver's flow. The optimisation update uses the sensitivities summed over
the managers with their `operatingPointWeight`. Checked against v1912 on
both multiPoint tutorials (gate `adjointMultiPoint`); several adjoint
Spalart-Allmaras solvers on one primal solver stay refused. The `partialVolume` objective
(`(V - V0)/V0` with `V = -1/3 sum Sf.Cf` over its patches, `V0` from
`initialVolume` or the starting mesh) has no flow dependence: its adjoint
fields stay zero and only its geometric terms enter the sensitivities.

The objective files `optimisation/objective/<time>/<name>Instant<solver>`
and `<name><solver>` are written as v1912 writes them. Supported:
the `PtLosses`, `force`, `moment` and `partialVolume` objectives (`force` has no `rhoInf` in
its coefficient, `moment` does, as in v1912), `adjointLaminar` with a
laminar primal, `adjointSpalartAllmaras` with a `SpalartAllmaras` primal
(either wall distance method), the
`surface`, `surfacePoints`, `volumetricBSplines`, `volumetricBSplinesFI`,
`Bezier`, `BezierFI` and `multiple` sensitivity types with `adjointMeshMovementSolver`
(`ma` is created as zero with fixed-value patches when the case has no
`0/ma`). The Bezier types read `optimisationDict/Bezier` (`nBezier`,
`confineX/Y/Zmovement`) and the `dxidXj_<i>` point tensor fields of the
start time; `BezierFI` solves `laplacian(m) = 0` for each free design
variable (solver `m`, `dxdbSolver { iters; tolerance; }`, default 1000 and
1e-7) with `m = dx/db` on the sensitivity patches, and both write
`optimisation/<type>Derivatives/` one row per free design variable
(`cp + direction*nBezier`), as v1912 does. `surface` writes the face sensitivities
`faceSensNormal<solver>(E)SI` (and `faceSensVec`, `faceSensNormalVec` with
`writeAllSurfaceFiles`), with the objectives' d(Sf)/dx term summed at the
patch points and averaged back to the faces as v1912 does
(`writeGeometricInfo` is refused). Primal field averaging
(`solutionControls { averaging { average true; startIter N; } }`) keeps
running means of `U`, `p`, `phi`, `nuTilda` and `nut` from iteration
`startIter` of every primal solve (written as `<name>Mean`); the adjoint,
the sensitivities and the printed objective (`<objective>Mean<solver>`
file) use them, as in v1912, also in the optimisation loop, where the
line-search merit is the mean objective. As in v1912 a `startIter` past
`nIters` turns the averaging off (with v1912's warning).

The primal and adjoint solvers take `momentumPredictor`, `consistent`
(SIMPLEC) and `nNonOrthogonalCorrectors` from their own
`solutionControls`, as v1912's SIMPLEControl does; fvSolution's `SIMPLE`
dictionary is read and has no effect. Patch lists (objectives,
sensitivities) also name patch groups (`inGroups`), as v1912's
`patchSet`. Three v1912 behaviours around a design update are kept: every
primal solve after the first validates the turbulence model (so Spalding
wall functions iterate once more, from their last value), after the mean
fields were reset; the wall functions' near-wall distances stay those of
the start mesh (v1912 recomputes them only while the mesh is flagged
changing, which the design update does not do), while the
Spalart-Allmaras wall distance follows the mesh; and a gradient in
fvSolution's `cache` (`grad(U)`) computed on the previous mesh is reused
until its field changes. Averaging with several primal solvers is refused. As in v1912 the scheme names then
follow the mean field names (`div(-phiMean,Ua)`, `grad(UMean)`), so a
case's `div(-phi,Ua)` entry no longer applies. The ATC limiter takes
`maskType faceCells` or `pointCells` (every cell touching a point of a
`zeroATCPatchTypes` patch) and `nSmooth` passes of v1912's localMin and
average smoother. Other
objectives, shape optimisation with Bezier,
cylindrical morphing boxes, adjoint turbulence models,
`adjointWallVelocityLowRe`,
`adjointOutletVelocityFlux` and `adjointZeroInlet` are refused.

`optimisationManager steadyOptimisation` runs the shape optimisation loop:
each time step of `controlDict` is an optimisation cycle. From the second
cycle on, the design update comes first: the `updateMethod`
(`steepestDescent`; `conjugateGradient` with `betaType` FletcherReeves,
PolakRibiere or PolakRibiereRestarted; the quasi-Newton `BFGS`, damped
`DBFGS` (`gamma`), limited-memory `LBFGS` (`nPrevSteps`) and `SR1`
(`ratioThreshold`), with `etaHessian`, `nSteepestDescent`,
`scaleFirstHessian` and `activeDesignVariables`; with adjoint solvers
marked `isConstraint true`, the constrained `SQP` (damped BFGS Hessian of
the Lagrangian, `dumpingThreshold`, Lagrange multipliers, the
`optimisation/objective/<time>/meritFunction` file, merit `J + mu |c|`
for the line search with `delta`) and `constraintProjection`
(`useCorrection`)) turns the control-point
sensitivities of the last cycle into a correction; with `lineSearch {
type ArmijoConditions; }` (`c1` in `ArmijoConditionsCoeffs`,
`initialStep`, `maxIters`, `extrapolateInitialStep`, `minStep`, and the
`bisection` (`ratio`) or `quadratic` (`minRatio`) `stepUpdateType`) each
trial step re-solves the primal equations and a rejected one resets the
mesh and control points (state in `<time>/uniform/lineSearch`); without `eta`, the
first step is scaled so the largest boundary displacement is
`maxAllowedDisplacement` (`meshMovement type volumetricBSplines`); the
control points move and the mesh points inside the boxes follow them
(`<time>/polyMesh/points` with `writeEachMesh`). Then the primal and the
adjoint solves sub-cycle the cycle's time step into `nIters` iterations
(`nInitialIters` in the first cycle), and the sensitivities are computed.
The objective files gain a row per cycle; the corrections go to
`optimisation/correction/` and `<time>/uniform/updateMethodDict`. After a
move the `advectionDiffusion` wall distance iterates on from the previous
distance, as v1912's (its meshWave predictor runs only once). As in
v1912 the `controlDict` function objects are not executed.

Continuation (the `BFGS-continuation` tutorial): a run started from a time
with a `uniform/updateMethodDict` reads the mesh points of that time, the
`parametricCoordinates<box>` field (`controlPointsDefinition fromFile` for
the control points) and the update method's state (`eta`; `BFGS` and
`SR1` `HessianInvOld`, `DBFGS` `HessianOld`, with `derivativesOld`,
`correctionOld` and `counter`; `conjugateGradient` `dxOld`, `sOld` and
`counter`), which every cycle writes in v1912's layout. The first cycle
takes the objective and sensitivities of the fields read (no adjoint
solve; the derivative files are named after that cycle) and updates the
design. Decomposed runs (`-parallel`) are supported, with v1912's
processor-boundary behaviour of the `advectionDiffusion` wall distance
(the meshWave distances seen across processor faces until the first
solve) and of adjoint Spalart-Allmaras (`r` and its derivatives zero on
processor patches); the point fields go to every processor. Refused: the
constrained update methods (`SQP` and
`constraintProjection` need constraint adjoint solvers), other mesh movements, `writeMeshQualityMetrics`, and
continuing `LBFGS`, `SQP`, `constraintProjection` or a line search.

Validation: the laminar sbend tutorial with tight linear solvers, 40 primal
and 40 adjoint iterations, matches v1912 to 3e-10 in `U`, `p`, `Ua`, `pa`,
`ma`, the sensitivity map and the objective; the laminar naca0012
tutorials (drag, lift, moment), 40 + 40 iterations, match to 3e-10 (`ma`)
and 4e-13 (sensitivity map); the turbulent sbend tutorials (lowRe and
highRe with wall functions) and naca0012 lift (wall functions, full
setup), 40 + 40 iterations, match to 3e-10 in every field (`nuTilda`,
`nuaTilda`, `da` included) and the sensitivity maps. The turbulent sbend
full setup (one morphing box, `multiple` with the FI, ESI and SI B-spline
types) reproduces v1912's parametric coordinates and control points
exactly and its control-point derivatives to 7e-11. Three cycles of the
sbend BFGS optimisation tutorials (40 + 40 iterations per cycle) match
v1912 to 1e-10: laminar, and turbulent with the advection-diffusion wall
distance run for a fixed 15 iterations (its 1e-6 stopping test is met at
round-off level on the moved meshes). Four cycles of the laminar tutorial
with `conjugateGradient` (PolakRibiereRestarted), `LBFGS`, `DBFGS` (its
damped update active) and `SR1` match to 1e-10, as do three cycles with
an Armijo line search (bisection, and quadratic steps with rejected trials). With the sbend tutorial's own
solver settings the converged sensitivity map agrees to 1.4e-5 (the linear
solvers differ, see [Linear solvers](numerics.md#linear-solvers-fvsolution)).

The library's utilities (`vela writeMorpherCPs`, `vela
writeActiveDesignVariables`, `vela computeSensitivities`) are described in
[utilities.md](utilities.md#adjoint-optimisation-utilities).

## nonNewtonianIcoFoam

As OpenFOAM v1912's solver: each time step updates the viscosity of
`transportModel` (any model of
[Generalised-Newtonian viscosity](#generalised-newtonian-viscosity), or
`Newtonian`) from the current `U`, then runs PISO on

    ddt(U) + div(phi,U) - laplacian(nu,U) - (grad(U) & grad(nu)) = -grad(p)

with the scheme names `laplacian(nu,U)`, `grad(U)` and `grad(nu)`. No
turbulence model is read; a `turbulenceProperties` that is not laminar is
refused.

Validation: the offsetCylinder tutorial (CrossPowerLaw, `leastSquares`
`grad(p)`, skewed cells), 10 steps with tight solvers, matches v1912 to
1e-12, and icoFoam on the same mesh to 1e-13. The Debian v1912 build
computes `grad(U) & grad(nu)` wrongly in every odd cell: the product is
written into `grad(nu)`'s storage and its y and z components read the
already-updated x (and y). The gate therefore runs Vela with
`VELA_EMULATE_V1912_ALIASING=1`, which repeats that defect (for validation
only), and checks that the exact product, Vela's default, does differ.

## dnsFoam

As OpenFOAM v1912's solver: icoFoam's equations in a box of uniform
hexahedra (the cell count must equal the box's cells per direction
multiplied, as `Kmesh` requires), with every time step

    ddt(U) + div(phi,U) - laplacian(nu,U) = force

solved before two (`nCorrectors`) PISO correctors. The force is an
Ornstein-Uhlenbeck process on the wave numbers `UOKlower < |K| < UOKupper`
(`UOalpha`, `UOsigma` in `constant/turbulenceProperties`), projected normal
to K and transformed to physical space. Vela draws the same random numbers
as v1912 (seed 123456, the drand48 engine, its Gaussian sample order), so a
run reproduces OpenFOAM's. The log shows `Number of forced K` and
`k(t)`, `epsilon(t)` and `U.f(t)`, and every write time adds the energy
spectrum `graphs/<time>/Ek.xy` (`graphFormat raw` only). As in dnsFoam, the
pressure gets no reference cell (its level comes from the linear solver),
the momentum predictor always runs, and the pressure always uses the `p`
solver settings (never `pFinal`). The transform runs on the host; decomposed
runs are refused.

Validation: the boxTurb16 tutorial (16^3 cells, `Gauss cubic` convection,
initial field from `boxTurb`), 10 steps with tight solvers, matches v1912
to about 2e-13 in U and phi, p without its mean, the logged k, epsilon and
U.f, and the spectra. Must-fail controls scale nu and UOsigma by 1.001.

## shallowWaterFoam

As OpenFOAM v1912's solver: the depth `h` and the momentum `hU` (read from
the start time; the bed height `h0` from `constant/h0` if present, else 0),
with `g`, `rotating` and `Omega` from `constant/gravitationalProperties`.
Each PIMPLE outer corrector solves

    ddt(hU) + div(phiv,hU) + (F ^ hU) = -|g| h grad(h + h0),   phiv = phi/interpolate(h)

(the Coriolis force F = ((2 Omega) & gHat) gHat explicit), then each
pressure corrector solves the depth equation

    ddt(h) + div(phiHbyA) - laplacian(|g| interpolate(h rAU), h) = 0

with phiHbyA carrying `interpolate(rAU)*ddtCorr(hU, phi)` and the bed slope,
and corrects `hU`. On 3D meshes `hU` is kept normal to g. Written fields:
`h`, `hU`, `phi`, `U = hU/h` and `hTotal = h + h0`. Solver settings `h`,
`hFinal`, `hU`, `hUFinal`; scheme names `div(phiv,hU)`, `grad((h+h0))`,
`laplacian(ghrAUf,h)`, `snGrad(h0)`.

Validation: the squareBump tutorial (CrankNicolson 0.9, LUST, three outer
correctors, rotating), 10 steps with tight solvers, matches v1912 to 1e-14
in all written fields; must-fail controls scale g and Omega by 1.001.

## Basic solvers: scalarTransportFoam and potentialFoam

`vela` runs these two OpenFOAM v1912 `basic` applications from the case's
`application` entry (or `-solver`):

- **scalarTransportFoam** reads `T`, `U` (and `phi` if present) and `DT`
  from `constant/transportProperties`, then each time step solves
  `ddt(T) + div(phi,T) - laplacian(DT,T) = fvOptions` with
  `SIMPLE/nNonOrthogonalCorrectors` correctors, `relaxationFactors`
  (equations `T`) and `residualControl`. `U` and `phi` stay frozen.
- **potentialFoam** sets `U` to zero (fixed-value patches keep their values;
  the others, `inletOutlet` included, become zero, as OpenFOAM's assignment),
  solves `laplacian(1, Phi) = div(phi)` with `potentialFlow/
  nNonOrthogonalCorrectors` correctors, corrects `phi`, reconstructs `U`
  and writes it at the start time. Options as OpenFOAM: `-writephi`,
  `-writePhi`, `-writep` (the approximate Euler pressure from the
  flow-direction-filtered `div(div(phi,U))`), `-initialiseUBCs`,
  `-withFunctionObjects` and `-pName`. `Phi` and `p` are read when the
  files exist; otherwise they are created with OpenFOAM's default types
  (`Phi` fixed where `p` is fixed, `p` fixed where `U` is not). MRF zones
  are refused.
- **overPotentialFoam** is potentialFoam on a `dynamicOversetFvMesh`: the
  mesh is moved once and the stencil built, then `potentialFlow/nCorrectors`
  correctors each restart from `phi = flux(U)`, solve `Phi` with the overset
  rows and reconstruct `U`; the fields OpenFOAM creates on the overset patch
  (`div(phi)`, `div(phi,U)`, ...) interpolate their interpolated cells. It
  always writes `phi`. The `inverseDistance` and `cellVolumeWeight` stencils
  are supported; `leastSquares` (the tutorial's) is refused for now.

Validation (tests/solvers/openfoam_validation.sh): the scalarTransportFoam
pitzDaily tutorial, plain and with a non-orthogonal corrector and
relaxation, matches v1912 to 4e-11 after 2 ms. potentialFoam matches `Phi`
and `phi` to 1e-13 on the pitzDaily tutorial and `U`, `Phi` and `phi` on a
Cartesian backward step. The Debian v1912 build evaluates a symmetric
tensor times a vector wrongly in every odd cell when the result reuses the
vector's storage: it uses the already-updated x component to compute y.
That spoils its reconstructed `U` on skewed cells (up to 1e6 m/s on the
pitzDaily mesh) and its `-writep` pressure (4.5% on the step), so those
two fields are checked by tests/solvers/potential_check.py: an independent
rebuild that reproduces OpenFOAM to 1e-14 when it repeats the defect and
Vela to 4e-10 when it does not. Vela computes the intended values.
overPotentialFoam's gate (overPotentialCylinder: the cylinder tutorial with
the inverseDistance stencil) runs Vela with `VELA_EMULATE_V1912_ALIASING=3d`,
which repeats the defect: `U`, `Phi` and `phi` match to 6e-12, `p` to 2e-8.

## boundaryFoam

`vela` runs OpenFOAM v1912's boundaryFoam: a 1D mesh between two parallel
wall faces (cyclic in the flow direction), no pressure field, and `Ubar`
(the mean velocity) in `constant/transportProperties`. Each time step
solves `divDevReff(U) == gradP + fvOptions` with the matrix source
projected on the flow direction and `relaxationFactors` (equations `U`),
then shifts `U` by `Ubar - UbarStar` (the volume-weighted mean along the
flow) and `gradP` by that shift over the mean of `1/A`, and corrects the
momentum transport model. At write times it writes `U`, the model fields
and the Reynolds stress `R` (with `k`'s patch types), and the raw graphs
`graphs/<time>/{Uf,k,epsilon,Rff,Rww,Rfw,u,v,w,uv,gammaDot}.xy` and
`graphs/<start time>/nu.xy` against the wall distance. `R` and the graphs
need a linear eddy-viscosity model with `k`, `epsilon` and `nut`; others
are refused. Every step prints v1912's near-wall line (`Rey`, `uTau`,
`nut+`, `y+`, `u+`, `k+`, `epsilon+` at the cell next to the first wall
face, from the wall-face devReff), which the boundaryWallFunctionsProfile
tutorial reads with foamLog. Decomposed runs are refused.

Validation (tests/solvers/openfoam_validation.sh): the
boundaryWallFunctions (kEpsilon) and boundaryLaunderSharma tutorials match
v1912 to 2e-11 in `U`, `k`, `epsilon`, `nut` and `R`, and to 1e-10 in every
graph, after 400 steps. Vela normalises the epsilon residual differently on
wall-function cells, so the gate runs a fixed number of k and epsilon
sweeps instead of a residual tolerance. The boundaryWallFunctionsProfile
tutorial at nu = 1e-2, 1e-5 and 1e-8 (1000 steps, fixed U sweeps too)
matches to 1e-12 at nu = 1e-2 and 1e-8, and to 2e-8 at nu = 1e-5, where the
solution alternates between two states and round-off grows; the near-wall
lines agree at every step.

## laplacianFoam and financialFoam

- **laplacianFoam** reads `T` and the diffusivity `DT`: the field
  `<time>/DT` when the file exists, else `DT` from
  `constant/transportProperties`. Each time step solves
  `ddt(T) - laplacian(DT,T) = fvOptions` `SIMPLE/nNonOrthogonalCorrectors`
  + 1 times (`residualControl` ends the run as in OpenFOAM). At write times
  it also writes `DT`, `gradTx`, `gradTy`, `gradTz` and `flux`
  (`DT*grad(T)`).
- **overLaplacianDyMFoam** is laplacianFoam on a `dynamicOversetFvMesh`:
  each step moves the mesh, rebuilds the stencil, interpolates `T` (as
  v1912's `interpolateFields`) and solves the `T` equation with the overset
  rows. `DT` comes from `constant/transportProperties`. At write times it
  writes `T`, `gradTx`, `gradTy`, `gradTz`, `cellTypes` and `zoneID` (no `DT`
  or `flux`). Gate overLaplacianHeatTransfer (the heatTransfer tutorial, 10
  steps, 1e-12).
- **financialFoam** reads `strike`, `r` and `sigma` from
  `constant/financialProperties`, sets `V = max(x - strike, 0)` on the cells
  and all patches, and solves
  `ddt(V) + div(phi,V) - Sp(div(phi),V) - laplacian(DV,V) = -Sp(r,V)` with
  `phi = (sigma^2 - r)(Cf & Sf)` and `DV = sigma^2 x^2/2`. It writes `V` and
  `delta = d(V)/dx` (from the step's starting `V`, as OpenFOAM) and the raw
  graphs `graphs/<time>/V.xy` and `delta.xy` (`graphFormat raw` only).

Validation (tests/solvers/openfoam_validation.sh): the laplacianFoam flange
tutorial (ANSYS tetrahedral mesh) matches v1912 to 2e-10 in all written
fields after 20 steps, with `DT` from transportProperties and as a
non-uniform field; the financialFoam europeanCall tutorial matches `V`,
`delta` and both graphs to 3e-10 after 250 steps.

## overPimpleDyMFoam (overset meshes)

Cases with `dynamicFvMesh dynamicOversetFvMesh`, `overset` patches, a
`zoneID` field and `oversetInterpolation { method inverseDistance; }` in
`system/fvSchemes` run as overPimpleDyMFoam. After each mesh motion
(`solidBody` with the motion functions of [Moving meshes](#moving-meshes))
VelaCFD recomputes the cell types (calculated, interpolated, hole) and the
donor stencils as OpenFOAM's inverseDistance does: holes are cells under a
wall of another zone, the donor is found with a face-cell wave, the stencil
is the donor and its face neighbours, weighted by inverse distance from the
acceptor centre. With `method cellVolumeWeight` the donors are instead all
the cells of other zones that overlap the cell, weighted by the overlap
volume (computed as OpenFOAM's meshToMesh does, by clipping the cells' tet
decompositions against each other), and a cell overlapping a wall cell of
another zone becomes a hole. As in OpenFOAM's dynamicOversetFvMesh, the
mesh moves by the displacement (old points plus new minus old), which can
differ from the motion solver's points in the last bit. Interpolated cells enter the pressure and momentum matrices
as extra off-diagonal entries, so the linear solvers couple across zones.
`cellTypes` and `zoneID` are written.

The solver follows overPimpleDyMFoam: `cellMask` and the face mask
(`localMin`), `Uf` and `phi` masking after each motion, `rAU` and `H`
interpolated, and the OpenFOAM side effects that change the numbers (every
field created on an overset patch is interpolated when its boundary is
updated unless its name is in `oversetInterpolationSuppressed`; the Courant
number sums are interpolated at acceptors). Not supported yet, and refused
by name: `trackingInverseDistance`,
turbulence models other than `kEpsilon`, `correctPhi`, `massFluxInterpolation`,
`moveMeshOuterCorrectors`, `oversetInterpolationRequired`, and cyclic
and AMI patches on overset meshes.

Decomposed runs (`-parallel`, after decomposePar) work with every overset
solver. With inverseDistance, trackingInverseDistance and leastSquares,
each processor searches only its own cells plus one layer of neighbours
from other processors: hole cutting, donor search, the hole and front walks
and the stencil weights are computed per processor with exchanges between
them, and the cell types and weights are those of the serial run. Where an
acceptor's centre lies on a face shared by two donor candidates, OpenFOAM's
face-cell walk order picks the donor; every processor replays that walk
from a small summary of the candidate cells, so the choice is the same.
Peak memory per processor is close to its share of the serial run (a
460k-cell cylinder on 4 processors: 0.66 to 0.72 GB each, against 1.1 GB
with the whole-mesh search). With cellVolumeWeight each processor cuts its
own cells into the zone meshes, copies in the cells of the other zones
(from any processor) whose boxes touch its own, and computes its own
cells' overlap volumes; the order in which OpenFOAM's overlap walk lists a
cell's donors sets the round-off of its weights, so every processor
replays that walk from a summary of the overlapping cell pairs. The
stencils are the whole-mesh search's to the bit (the same 460k-cell
cylinder: 0.22 to 1.17 GB per processor, against 0.68 to 1.43 GB). With
`VELA_OVERSET_WHOLE_MESH=1` every processor reads the undecomposed mesh
next to the processor directories (`constant/polyMesh`) and decomposePar's
`*ProcAddressing` files, gathers the moved points and builds the stencil
on the whole mesh. Donors on other
processors are exchanged before each interpolation, and they couple the
matrix rows of their acceptors as one-sided processor interfaces (as
OpenFOAM's stencil interfaces): a decomposed run matches the serial run to
round-off, and the "Overset analysis" lines count the interpolated cells by
where their donors are, as OpenFOAM's do. OpenFOAM v1912's own decomposed
runs do not always match its serial ones: simpleRotor on 2 processors does
(1e-11, and VelaCFD's matches it), but on 4 processors it leaves the serial
run at the rotor angle where 8 interpolated cells first have all their
donors on other processors (1e-5 in p), and its cellVolumeWeight cases
(twoSimpleRotors, overLaplacianDyMFoam heatTransfer) differ by 1e-3.
Overset patches are written with `type overset` for every field (a motion
field's `cellMotion` names `patchType overset`), as reconstructPar
requires. The tutorials' `0.orig` has no values on the overset patches,
which decomposePar needs: copy it to `0` before subsetMesh, which writes
them.

With `kEpsilon`, k, epsilon and nut (and their old-time values) are
interpolated with U and p at every mesh update, as OpenFOAM interpolates
every registered field. `oversetAdjustPhi yes` scales each zone's fluxes on
the faces between calculated and interpolated cells so that the zone's
fringe outflow balances its inflow. The overset matrix uses OpenFOAM's
layout: each acceptor-donor pair becomes an extra face of an extended
addressing in upper-triangular order, with the coefficient on the
acceptor's side. Mesh motion can be `solidBody` or the Laplacian motion
solvers.

## overSimpleFoam (overset meshes)

Steady cases with the same overset setup (`dynamicOversetFvMesh`, `overset`
patches, `zoneID`, inverseDistance) run as overSimpleFoam. The mesh is
updated once at start-up (cell types and stencils), then each SIMPLE
iteration follows OpenFOAM's overSimpleFoam: the momentum equation with the
masked pressure gradient, `rAU` from the interpolated diagonal, `HbyA` and
`rAUf` masked by `cellMask` and the face mask, `adjustPhi` and optional
`oversetAdjustPhi`, the pressure equation, explicit pressure relaxation and
`U = HbyA - rAU cellMask grad(p)` interpolated at acceptors. Laminar and
`kEpsilon` cases are supported; `massFluxInterpolation` and `consistent`
are refused by name. When an interpolated or hole row has no diagonal
(cells whose stencil is all holes), the normalisation borrows the average
of its neighbours, as OpenFOAM does.

## Validation

Compared with OpenFOAM v1912 (Ubuntu 24.04 `openfoam` package) on the same
meshes, with linear-solver tolerances tightened to 1e-12 so that differences
in solver iteration paths do not hide discretisation differences:

| Case | Settings | Result |
|---|---|---|
| cavity, pimpleFoam | PISO (1 outer, 2 correctors), Euler, linear | U, p, phi identical to printed precision after 100 steps |
| cavity, pimpleFoam | backward, 3 outer correctors, SIMPLEC, U/p relaxation, adjustable time step with `adjustableRunTime` writes, linearUpwind | identical time-step sequence and fields |
| pitzDaily, simpleFoam, laminar (nu = 1e-3) | tutorial schemes (bounded linearUpwind, SIMPLEC, GAMG) | identical residual history; U and p identical to printed precision |
| pitzDaily, simpleFoam, kEpsilon | tutorial schemes (bounded limitedLinear for k and epsilon), 10 iterations from a non-uniform start | U, p, k, epsilon, nut agree to about 1e-10 |
| pitzDaily, pimpleFoam, kEpsilon | tutorial (Euler, PISO mode, adjustable time step, Final settings) | identical time steps; fields agree to about 1e-10 |
| pitzDaily, simpleFoam, kEpsilon | the tutorial as distributed | converged in about 291 iterations (OpenFOAM: 282); fields within 2.5% |
| pitzDaily, simpleFoam, kOmegaSST | tutorial schemes (bounded limitedLinear for k and omega), 10 iterations from a non-uniform start | U, p, k, omega agree to about 1e-9, nut to about 2e-8 |
| pitzDaily, simpleFoam, kEpsilon and kOmegaSST | tutorial schemes, 10 iterations from the tutorial's uniform fields | fields agree to about 1e-8 (nut 8e-8) |
| RAS cavity (pisoFoam tutorial as pimpleFoam), kEpsilon | tutorial schemes (limitedLinearV U, limitedLinear k and epsilon), 20 steps from uniform fields | fields agree to about 1e-8 |
| RAS cavity, kOmegaSST | vanLeer for U, k and omega, 20 steps from uniform fields | fields agree to about 1e-8 |
| pitzDaily, pimpleFoam, kOmegaSST | tutorial with omega added | identical time steps; fields agree to about 1e-11 |
| backwardFacingStep2D, simpleFoam, kOmegaSST | tutorial schemes (LUST for U, limitedLinear for k and omega, nutUBlendedWallFunction, symmetryPlane), 3 iterations from OpenFOAM's iteration 500, PCG for p | fields agree to about 1e-8 |
| backwardFacingStep2D, simpleFoam, kOmegaSST | the tutorial as distributed, 2000 iterations (neither code reaches residualControl) | fields agree to about 1% in the L2 norm, less than OpenFOAM's own change between iterations 1900 and 2000 |
| pitzDaily, simpleFoam, kOmegaSST | the tutorial as distributed, RASModel kOmegaSST | converged in about 388 iterations (OpenFOAM: 381); U and p within 1%, k and omega within 2%, nut within 10% in a few cells |
| pitzDaily, simpleFoam, realizableKE | tutorial schemes, 10 iterations from the k-epsilon non-uniform start | fields agree to about 2e-8 |
| pitzDaily, simpleFoam, kOmega | tutorial schemes, 6 iterations from the k-omega SST non-uniform start (later the limitedLinear limiter at a flat omega extremum amplifies round-off) | fields agree to about 5e-8 |
| pitzDaily, simpleFoam, LaunderSharmaKE | tutorial schemes, 10 iterations from the k-epsilon non-uniform start with low-Re wall conditions | fields agree to about 1e-8 |
| pitzDaily, simpleFoam, LamBremhorstKE and LienLeschziner | as LaunderSharmaKE | fields agree to about 1e-8 (LamBremhorstKE nut 1e-7) |
| pitzDaily, simpleFoam, ShihQuadraticKE and LienCubicKE | ShihQuadraticKE from the k-epsilon start, LienCubicKE from the low-Re start, `div(nonlinearStress) Gauss linear`, 10 iterations | fields agree to about 1e-9 (nut 1e-7 to 5e-7); zeroing the nonlinear coefficients changes U by 5 to 11% |
| pitzDaily, simpleFoam, qZeta | low-Re start, isotropic and anisotropic fMu, 10 iterations | fields agree to about 1e-8 |
| pitzDaily, simpleFoam, kkLOmega | k-omega SST start with kt = kl = k, zero on the walls, 5 iterations (OpenFOAM against itself with tighter solver tolerances already differs by 6e-6 in nut after 10) | fields agree to about 5e-7 |
| pitzDaily, simpleFoam, kOmegaSSTSAS | tutorial schemes, cubeRootVol delta, 10 iterations from the k-omega SST non-uniform start | fields agree to about 3e-8 (the SAS source changes k by 11% against kOmegaSST) |
| pitzDaily, simpleFoam, v2f | tutorial v2 and f fields and schemes, 10 iterations from a 3-iteration upwind start | fields agree to about 1e-7 |
| pitzDaily, simpleFoam, kEpsilonPhitF | tutorial schemes, 10 iterations from the k-epsilon start plus 3 upwind-phit iterations | fields agree to about 1e-7 |
| pitzDaily, simpleFoam, RNGkEpsilon | tutorial schemes, 10 iterations from the k-epsilon non-uniform start | fields agree to about 1e-8 |
| pitzDaily, simpleFoam, kEpsilon | nutkRoughWallFunction (transitional and fully rough Ks+), nutUWallFunction, nutURoughWallFunction and nutTabulatedWallFunction (wallFunctionTable Spalding table) on the walls; 10 iterations from the non-uniform start | fields agree to about 1e-8 (nut 3e-8); each law changes nut by 2 to 37% against nutkWallFunction |
| pitzDaily, simpleFoam, kEpsilon | kLowReWallFunction for k on both walls (default and custom coefficients); fixedShearStress (tau = -0.05 along x) on the upper wall; 10 iterations from the non-uniform start | fields agree to about 1e-9 |
| TJunctionFan, pimpleFoam, kEpsilon | the tutorial's fan cyclic (jumpTable polynomial), wall baffles and fanPressure inlet from createBaffles; linearUpwind U (limitedLinearV follows round-off even without the fan); adjustable step, 19 steps to 0.02 s | identical time steps; fields agree to about 1e-9 (k, nut 7e-9) |
| TJunctionSwirlFan, pimpleFoam, kEpsilon | TJunctionFan with a `swirlFanVelocity` U on the fan (rpm 200000, rEff 0.005: about 1 m/s of swirl against 12 m/s through-flow) | identical time steps; fields agree to about 1e-10 (nut 3e-9) |
| cavityFine, cavityGrade, cavityHighRe, cavityClipped, icoFoam | the tutorial Allrun chain: mapFields (-consistent, or the mapFieldsDict) from the previous case's state, then 10 to 20 steps (`tests/solvers/tutorial_variants_validation.sh`) | identical time steps; fields agree to about 1e-12 |
| cavityMappingTest, elbow, icoFoam; porousBlockage, pisoFoam | mapFields function object onto the coarseMesh region; the fluentMeshToFoam elbow mesh; explicitPorositySource on a topoSet zone | fields (and the mapped coarse U) agree to about 1e-11 |
| divergenceExample, scalarTransportFoam | all 14 schemes of the tutorial's schemesToTest, 100 steps with the line sample; MUSCL, QUICK, SuperBee, UMIST and limitedLinear 0.2 one step at a time from OpenFOAM's states (their limiters follow round-off-level values ahead of the front, so whole runs drift apart in any two codes) | T and the sample agree to about 4e-10 |
| cavity, icoFoam, QUICKV, SFCDV, SuperBeeV, UMISTV, QUICK, SFCD for U | 10 steps from the developed flow at 0.5 | fields agree to about 1e-12 |
| damBreakFine (interFoam laminar and RAS), damBreak4phaseFine (multiphaseInterFoam and multiphaseEulerFoam) | the tutorials' fine meshes, serial, 0.02 s with the adjustable time step | identical time steps; fields agree to about 1e-7 (MULES), Euler phase velocities weighted by their phase fraction |
| sloshingTank2D3DoF, sloshingTank3D, sloshingTank3D3DoF, interFoam (solidBody SDA) | 0.25 s with the adjustable time step; Vela emulates the Debian v1912 build's reconstruct defect on even cells (`VELA_EMULATE_V1912_ALIASING=even`), and the gate checks that the runs differ without it | identical time steps; fields agree to about 5e-11 |
| atmBoundaryLayer and atmBoundaryLayerRestart, simpleFoam, kEpsilon | the turbineSiting tutorial's conditions on a block mesh: `atmBoundaryLayerInletVelocity`/`K`/`Epsilon` inlet, `nutkAtmRoughWallFunction` (z0 0.1) on the rough floor; 20 iterations, then a restart from OpenFOAM's time 10 (its written `z0 constant 0.1` form) | fields agree to about 1e-10 |
| pipeSwirlInlet and pipeScaledInlet, simpleFoam, realizableKE | the pipe sector with cyclic sides and a `swirlInletVelocity` inlet (tangential velocity tabulated against the radius), then the same as the `refValue` of a `scaledFixedValue` scaled 0.5 to 1.5 over the iterations; the tutorial's `cache { grad(U); }` is removed (v1912 reuses the grad(U) the turbulence model cached before the inlet first updated) | fields agree to about 1e-11 |
| planarContraction and planarPoiseuille, pimpleFoam, Maxwell | tutorial schemes (vanAlbada sigma), 100 and 400 steps, solver tolerance 1e-14; must-fail control scales nuM by 1.001 | identical time steps; U, p and sigma agree to about 1e-11 |
| pitzDaily, simpleFoam, SpalartAllmaras | nuTilda inlet 4 nu, limitedLinear, nutUSpaldingWallFunction and nutLowReWallFunction; 6 iterations from a non-uniform start | fields agree to about 1e-8 |
| pitzDaily LES, pisoFoam | Smagorinsky, WALE and kEqn with cubeRootVol, Smagorinsky with maxDeltaxyz, kEqn with Prandtl; fixed inlet, 20 steps from a 20-step kEqn start | identical time steps; fields agree to about 1e-10 |
| pitzDaily LES, pisoFoam | SpalartAllmarasDES/DDES (Spalding walls) and kOmegaSSTDES/DDES (k and omega wall functions); 20 steps from a 20-step DES start | identical time steps; fields agree to about 1e-9 |
| pitzDaily, simpleFoam, kEpsilon | flowRateInletVelocity (table), pressureInletOutletVelocity, totalPressure, turbulentIntensityKineticEnergyInlet, turbulentMixingLengthDissipationRateInlet; 10 iterations | fields agree to about 1e-9 |
| pitzDaily, simpleFoam, kOmegaSST | surfaceNormalFixedValue with a ramp, fixedMean p; 6 iterations | fields agree to about 1e-9 |
| pitzDaily, simpleFoam, kOmegaSST | turbulentIntensityKineticEnergyInlet, freestream k, turbulentMixingLengthFrequencyInlet; 6 iterations | fields agree to about 1e-9 |
| cavity, pimpleFoam | `CrankNicolson 0.9`, 10 steps (t = 0.05, flow still developing) | U, p and phi agree to about 1e-12 |
| cavity, pimpleFoam | uniformFixedValue lid velocity from a table | fields agree to about 1e-11 |
| pitzDaily, simpleFoam, laminar | vanAlbada, linearUpwindV, limitedLinearV for U, 5 iterations from OpenFOAM's iteration 5 | fields agree to about 1e-9 |
| 5° wedge pipe, simpleFoam, laminar | wedge patches, fixedMean outlet pressure; 30 iterations | fields agree to about 1e-11 |
| T3A flat plate, simpleFoam, kOmegaSSTLM | tutorial, 10 iterations, PCG p at 1e-15 | fields (with ReThetat and gammaInt) agree to about 4e-9 |
| pitzDaily LES, pisoFoam | Smagorinsky and kEqn with vanDriest, WALE with smooth, Smagorinsky with maxDeltaxyzCubeRoot; 20 steps from the kEqn start | identical time steps; fields agree to about 6e-10 |
| periodicHill (40x32x16), simpleFoam and pimpleFoam | steadyState (SpalartAllmaras, meanVelocityForce, upwind nuTilda) 3 iterations; transient (SpalartAllmarasIDDES, hmax maxDeltaxyzCubeRoot, DEShybrid for U, with the tutorial's CDES and with CDES 0.02 so that sigma varies) 5 steps from it (tests/solvers/les_tutorials_validation.sh) | identical time steps; fields agree to about 1e-10 |
| surfaceMountedCube fullCase (19800 cells), pimpleFoam | inlet boundaryData from OpenFOAM's initChannel; turbulentDFSEMInlet, timeVaryingMappedFixedValue nuTilda, SpalartAllmarasIDDES, DEShybrid, leastSquares; 5 steps (tests/solvers/les_tutorials_validation.sh) | identical time steps; fields agree to about 1e-9 |
| pitzDaily LES, pisoFoam | dynamicKEqn (the tutorial's model, simple filter) with cubeRootVol, Prandtl and vanDriest; 20 steps from the kEqn start | identical time steps; fields agree to about 3e-10 |
| pitzDaily LES, pisoFoam | laplace test filter (widthCoeff 24): dynamicKEqn 20 steps, dynamicLagrangian 1 step | identical time steps; fields agree to about 1e-10 |
| pitzDaily LES, pisoFoam | dynamicLagrangian from a 20-step dynamicLagrangian start: 1 step (all fields) and 20 steps (U, p, phi) | 1 step: about 1e-8 (nut), 1e-11 (others); 20 steps: about 1e-6 (round-off in flm near 0 is amplified by (flm fmm)^(1/8)) |
| pitzDaily, simpleFoam, LRR and SSG | R = 2/3 k I from the k-epsilon non-uniform start, limitedLinear for R, LRR with wall reflection, and LRR with couplingFactor 0.5; 10 iterations | fields agree to about 1e-9 |
| pitzDaily, pimpleFoam, LRR | the LRR start with the pimpleFoam tutorial settings, upwind R; 11 steps | identical time steps; fields agree to about 1e-9 |
| pitzDaily LES, pisoFoam | DeardorffDiffStress from the kEqn start (R = 2/3 k I, R = 0 on walls), limitedLinear R, cubeRootVol and vanDriest; 20 steps | identical time steps; fields agree to about 3e-10 |
| pitzDaily LES, pisoFoam | SpalartAllmarasIDDES and kOmegaSSTIDDES with IDDESDelta; 20 steps from a 20-step DES start | identical time steps; fields agree to about 5e-10 |
| pitzDaily LES, pisoFoam | SpalartAllmarasDDES and kOmegaSSTDES with vanDriest (calcInterval 1 and 2); 20 steps from a 20-step DES start | identical time steps; fields agree to about 6e-10 |
| pitzDaily, simpleFoam, laminar | CrossPowerLaw (shear-thinning) fluid; 50 iterations | fields agree to about 1e-10 |
| cavity, pimpleFoam | HerschelBulkley and BirdCarreau fluids; 100 steps | fields agree to about 1e-12 |
| pitzDaily, simpleFoam / pisoFoam | CrossPowerLaw fluid with kEpsilon, kOmegaSST, SpalartAllmaras (Spalding walls) and LES Smagorinsky with vanDriest | fields agree to about 2e-8 |
| cavityRefine, pimpleFoam (adaptive refinement) | the cavity made 3-D (8^3, walls), `dynamicRefineFvMesh` on p with refinement to level 2 and unrefinement, 20 steps | identical time steps; U, p, phi, Uf and cellLevel agree to about 1e-13, compared by cell and face position |
| cavityRefine2DMRF, pimpleFoam (adaptive refinement, MRF) | cavityRefine2D with an MRF zone (a topoSet cellZone in a corner, 20 rad/s, walls not rotating) refined and unrefined with the mesh | U, p, phi, Uf and cellLevel agree to about 1e-13 |
| cavityRefineRestart, cavityRefine2DRestart, pimpleFoam (adaptive refinement) | OpenFOAM runs cavityRefine and cavityRefine2D to the middle time; both codes restart from the refined mesh written there and refine and unrefine it further | U, p, phi, Uf and cellLevel agree to about 1e-12 |
| cyclicRefine, cyclicRefine3D, pimpleFoam (adaptive refinement, cyclic) | a channel periodic in x driven by its top wall with a setFields disturbance: 2-D (10 x 10 x 1) refined and unrefined across the cyclic, and 3-D (8 x 8 x 4) over 15 steps | U, p, phi, Uf and cellLevel agree to about 1e-13 at every step |
| cyclicRefineRotational, pimpleFoam (adaptive refinement, rotational cyclic) | a 90° annular sector (6 x 8 x 3) with its sides as a rotational cyclic pair, driven by its outer wall with a setFields disturbance next to one side, 15 steps to two levels with unrefinement; and restarts from OpenFOAM's and VelaCFD's middle-time mesh | U, p, phi, Uf and cellLevel agree to about 1e-13 at every step |
| cyclicAMIRefineRotational, pimpleFoam (adaptive refinement, cyclicAMI) | the same sector with cyclicAMI sides, refined on each side independently (non-matching AMI faces in a closed domain), and restarts | U, p, phi, Uf and cellLevel agree to about 1e-11 at every step |
| prismRefineZones, pimpleFoam (adaptive refinement, zones) | prismRefine to the first unrefinement with an oriented faceZone across the pipe, a faceZone on the outlet, an overlapping copy of the first, and a pointZone | fields agree to about 1e-11; zone members and orientations identical |
| wedgeRefine, prismRefine, pimpleFoam (adaptive refinement) | a 5° pipe slice (40 x 12, prisms at the axis): as a wedge with a steady inlet, 3 steps; and with walls instead of the wedge and axis patches and a pulsing inlet, refined and unrefined over 20 steps | U, p, phi, Uf and cellLevel agree to about 1e-11 |
| cavityRefine2D, pimpleFoam (adaptive refinement) | the 2-D cavity (10 x 10 x 1, empty front and back) with the same refinement, refined in 3-D as v1912 does, 10 steps | U, p, phi, Uf and cellLevel agree to about 1e-12 |
| cavityRefine_kEpsilon, cavityRefine_realizableKE, cavityRefine_kOmegaSST, pimpleFoam (adaptive refinement, RAS) | cavityRefine with the pisoFoam RAS cavity's turbulence fields and wall functions, 20 steps (realizableKE: k and epsilon with minIter 40) | U, p, phi, Uf, k and epsilon agree to about 1e-12; omega (up to 3e5 at walls) and nut to about 5e-10 |
| damBreakWithObstacle_kOmegaSST, interFoam (adaptive refinement, RAS) | the damBreakWithObstacle refinement gate with the tutorial's k, omega and nut fields and kOmegaSST, 50 steps that refine and unrefine | all fields, k, omega and nut agree to about 1e-9 |
| mixerVesselAMI2D, pimpleFoam (moving mesh) | rotor zone turning (solidBody rotatingMotion) inside a sliding cyclicAMI, laminar, tutorial's adjustable time step to t = 0.1; again with `moveMeshOuterCorrectors yes` and `correctPhi no` | identical time steps; U, p, phi and meshPhi agree to about 1e-10 |
| mixerVesselAMI2DSpinUp, mixerVesselAMI2DPolynomial, pimpleFoam (moving mesh) | the same rotor spinning up: `omega` a table and a polynomial of time | identical time steps; about 2e-11 |
| movingCone, pimpleFoam (Laplacian mesh motion) | cone pushed through a wedge mesh, points moved by `velocityComponentLaplacian` (directional diffusivity), `correctPhi`, 20 steps | U, p, phi, meshPhi, cellMotionUx and pointMotionUx agree to about 3e-9 |
| movingCone with displacementLaplacian | the same cone, `displacementLaplacian` with `inverseDistance (movingWall)`, slip and wedge point constraints, 20 steps | U, p, phi, meshPhi, cellDisplacement and pointDisplacement agree to about 5e-9 |
| skewed channel, pimpleFoam (moving mesh) | the deforming channel on an irregular 3-D mesh (skewed, graded block with the interior points moved pseudo-randomly); displacementLaplacian with the uniform, inverseFaceDistance, inversePointDistance and file diffusivities, displacementSBRStress with inverseVolume, velocityLaplacian with motionDirectional, 20 steps | U, p, phi, meshPhi and the motion fields agree to about 3e-11 |
| movingCone with the other diffusivities | the same, with `quadratic inverseDistance`, `exponential 2000 inverseDistance` and `inverseVolume` | the same fields agree to about 5e-9 |
| movingChannelSolidBody | the deforming channel turned about its centre at 5 rad/s by `solidBodyDisplacementLaplacian` while its top wall comes down, 20 steps | U, p, phi, meshPhi and the displacement fields agree to about 1e-12 |
| movingChannelMulti | the deforming channel as two cellZones under `dynamicMultiMotionSolverFvMesh`: displacementLaplacian on the left, a translating solid body on the right, 20 steps | U, p, phi, meshPhi and the displacement fields agree to about 1e-12 |
| movingChannelMRF | the deforming channel with an MRF zone (5 rad/s) over cells that deform with the top wall; the bottom wall inside the zone rotates with it, 20 steps | U, p, phi, meshPhi, Uf and cellDisplacement agree to about 3e-11 |
| sixDoFNewmark, sixDoFSymplectic, sixDoFCrankNicolson, pimpleFoam (rigid body) | the floatingObject tutorial's box in a closed tank of one fluid (rhoInf 1000), `sixDoFRigidBodyMotion` with each integrator: Newmark with relaxation, damping, line and axis constraints, a spring and `moveMeshOuterCorrectors`; symplectic with all five restraints; Crank-Nicolson with an axial spring and a damper; 10 steps, and a restart from the middle time | U, p, phi, meshPhi, Uf and pointDisplacement agree to about 1e-11, the body state (`uniform/sixDoFRigidBodyMotionState`) to about 1e-12 |
| sixDoFPointConstraint, sixDoFOrientationConstraint, sixDoFAxisConstraintCrankNicolson, pimpleFoam (rigid body) | the same box: Newmark with the point (and an axis) constraint, Crank-Nicolson with the orientation constraint and with an axis constraint (`voc` 0.6), damped; the start's angular momentum is not along the allowed axes | as above |
| rigidBodyTree, rigidBodyPrescribedRotation, pimpleFoam (rigid bodies on joints) | the box carrying an arm (rotated transform, Rz and Pa joints) carrying a sphere (Rx), springs and dampers on the children; the box carrying a body spun by `prescribedRotation` (a table of omega, a reference orientation off the body's, `nIter 2`, relaxation) | U, p, phi, meshPhi, Uf and pointDisplacement about 1e-11, the joint state about 1e-12 |
| rigidBodyNewmark, rigidBodySymplectic, rigidBodyCrankNicolson, pimpleFoam (rigid body on joints) | the same box under `rigidBodyMotion` (rhoInf 1000): Newmark with a cuboid on Px, Pz and Rzyx joints, relaxation, a spring, a linear and a spherical angular damper and `moveMeshOuterCorrectors`; symplectic with a general rigid body (inertia tensor, offset centre of mass, rotated transform) on Pa, Ra and Rz joints and an axial angular spring; Crank-Nicolson with a sphere on Pxyz and Rxyz joints; 10 steps, and a restart from the middle time | U, p, phi, meshPhi, Uf and pointDisplacement agree to about 1e-11, the joint state (`uniform/rigidBodyMotionState`) to about 1e-11 |
| point mesh-motion conditions, pimpleFoam (moving mesh) | a 2-D box around a square body moved by `angularOscillatingDisplacement` (outer walls `zeroFixedValue`), `angularOscillatingVelocity` (also restarted from OpenFOAM's middle time, reading its `p0`), `oscillatingVelocity`, `waveDisplacement`, `timeVaryingUniformFixedValue` (vector and scalar table files), `uniformInterpolatedDisplacement` (two time directories and `constant`), `surfaceSlipDisplacement` (nearest onto a box surface, pointNormal and fixedNormal onto a curved one) and `sixDoFRigidBodyDisplacement` (coupled, restarted, and uncoupled), displacementLaplacian, velocityLaplacian and displacementComponentLaplacian, 20 steps (tests/solvers/point_motion_bc_validation.sh) | U, p, phi, meshPhi and the motion fields agree to about 1e-11 |
| movingConeComponent, movingConeVelocity | the cone moved by `displacementComponentLaplacian` (x) and by `velocityLaplacian`, uniform diffusivity, 20 steps | U, p, phi, meshPhi and the motion fields agree to about 5e-9 |
| movingCone with `moveMeshOuterCorrectors` | both cones with two outer correctors and the mesh moved in each | U, p, phi, meshPhi and the motion fields agree to about 7e-9 (velocityComponentLaplacian) and 5e-9 (displacementLaplacian) |
| movingCone with `frozenPointsZone` | the displacementLaplacian cone with a 410-point zone at the tip held fixed (the zone changes the fields by 2.5e-2) | U, p, phi, meshPhi, cellDisplacement and pointDisplacement agree to about 5e-9 |
| periodic deforming channel, pimpleFoam (moving mesh) | the channel made cyclic in x, a section of the top wall moving down and an outlet in the bottom; displacementLaplacian (uniform and inverseVolume) and velocityComponentLaplacian, 20 steps | U, p, phi, meshPhi and the motion fields agree to about 1e-11 |
| deforming channel, pimpleFoam (moving mesh) | 2-D channel whose top wall moves down (displacementLaplacian, one empty patch for both planes), laminar and with each of 25 RAS, LES and DES models from uniform start fields, 20 steps | U, p, phi, meshPhi and the model fields agree to 1e-8 |
| mixerVesselAMI2D with kOmegaSST (moving mesh) | the same rotor with kOmegaSST and wall functions on rotor and stator, upwind k and omega, fixed step 2e-4 to t = 0.1 (500 steps) | U, p, k, omega and nut agree to about 1e-10; without the wall-distance update nut is off by 5e-7 |
| simpleRotor, overPimpleDyMFoam (overset) | the tutorial (rotor zone turning inside a background zone, inverseDistance, PISO without momentum predictor, adjustable time step) to t = 0.1, p solved to 1e-14 | identical cell types and time steps; U, p, phi, Uf and meshPhi agree to about 1e-11 |
| twoSimpleRotors, overPimpleDyMFoam (overset) | the tutorial (two counter-rotating rotors over a background and over each other, cellVolumeWeight stencil, adjustable time step) to t = 0.01, p solved to 1e-14 | identical cell types, stencils and time steps; U, p, phi, Uf and meshPhi agree to about 1e-10 |
| cylinder, overPimpleDyMFoam (overset) | the tutorial (static cylinder mesh merged into a background, kEpsilon, oversetAdjustPhi, displacementLaplacian motion) to t = 1 (200 steps), solvers to 1e-14; later, vortex shedding amplifies round-off (OpenFOAM against itself with p solved to 1e-13 differs by 1e-3 at t = 1.5) | identical cell types; U, p, phi, Uf, k, epsilon and nut agree to about 3e-11 |
| aeroFoil, overSimpleFoam (overset) | the tutorial (aerofoil mesh merged into a background, kEpsilon), 5 iterations, solvers to 1e-14; the start-up transient grows round-off about tenfold per iteration (OpenFOAM against itself too), so the gate stops early | identical cell types; U, p, phi, k, epsilon and nut agree to about 1e-9 |

Most steady k-epsilon and k-omega SST comparisons start from 3 upwind
iterations, a developed and non-uniform state. On a uniform field the
limitedLinear limiter is decided by the sign of round-off in the cell
gradients (0/0 in its gradient ratio), so a uniform start reproduces
OpenFOAM only if that round-off is the same. VelaCFD computes the mesh
geometry with OpenFOAM's operations in OpenFOAM's order and reads ASCII
numbers as OpenFOAM does (in long double, then rounded), so cell centres and
volumes are identical to OpenFOAM's to the last bit, and the uniform-start
cases below (pisoFoam's RAS cavity, pitzDaily) match too. Decomposed runs
still sum processor-boundary faces in another order, see
[parallel.md](parallel.md).

Round-off differences grow during the first iterations of these steady runs
(the limiter and the bounded schemes switch on round-off, and the early
iterations are far from converged): for both models the fields agree to
about 1e-9 after 10 iterations, 1e-6 after 30 and 1e-3 to 1e-2 after 50,
and the converged solutions agree to the convergence level of the
tutorial. The tight comparisons therefore stop at 10 iterations.

On backwardFacingStep2D the comparison starts from a developed state: on
the early, nearly uniform fields the nutUBlendedWallFunction value u_tau^2/
|grad U| - nu cancels to a few significant digits, so round-off differences
in the wall nut reach 1e-3 within two iterations (in OpenFOAM as well). The
pressure equation uses PCG there because GAMG stalls above the tight 1e-12
tolerance on this mesh, in both codes (OpenFOAM's at about 1e-11, VelaCFD's
earlier); with the tutorial's relTol 0.1 both converge normally.

With the tutorials' own tolerances the residual histories differ in the third
digit because the linear solvers take different paths (multicolour smoothers
and coefficient-weighted GAMG agglomeration, see `numerics.md`); converged
fields agree. On laminar pitzDaily GAMG takes 22 cycles on the first
pressure solve (OpenFOAM 18), and `residualControl` is reached after 318
instead of 253.

`tests/solvers/test_incompressible.cpp` runs in CI: the cavity against
OpenFOAM values, and plane Poiseuille flow (SIMPLE and SIMPLEC) against the
analytical profile. `tests/io/openfoam_compat.sh` and
`tests/solvers/openfoam_validation.sh` additionally run VelaCFD against a
real OpenFOAM installation on generated tutorial cases (the comparisons in
the table above), with `vela -strict`.

### Gates

Each tight comparison in `openfoam_validation.sh` has a **must-fail
control**: the VelaCFD copy of the case is run again with nu changed by
0.1%, and the same comparison must fail. This proves that the threshold
would catch a real change rather than passing anything.

**Determinism.** VelaCFD uses no atomic operations, so a run repeated on the
same device gives bit-identical results, steady or transient.
`tests/solvers/test_determinism.cpp` (a ctest, so it also runs on the GPU
pods) repeats a transient cavity with outer correctors, SIMPLEC, relaxation
and GAMG and compares U, p and phi bit for bit; the validation script
repeats the k-epsilon pitzDaily with binary output and compares the files
byte for byte. In both, a control run with nu moved by one unit in the last
place must give different bits.

## Performance

Laminar pitzDaily refined to 990,225 cells, `velaSimple`, 100 SIMPLE
iterations, tutorial schemes and GAMG for pressure, in double precision:

| | Wall time | Per iteration |
|---|---|---|
| VelaCFD 0.1, NVIDIA A100 80GB PCIe | 10.4 s | 0.068 s |
| OpenFOAM v1912 `simpleFoam`, one CPU core | 193 s | about 1.9 s |

That is about 18x one OpenFOAM core. On the 12,225-cell tutorial mesh the
GPU is about as fast as one CPU core (0.0089 s per iteration): small meshes
are limited by kernel launch overhead, which the [roadmap](roadmap.md)
addresses. The OpenFOAM timings come from a shared GitHub runner and vary
by about 10% between runs.

To see where the time goes, set `VELA_PROFILE`:

- `1`: wall time, kernel launches, copies and allocations per solver phase;
- `2`: every kernel, copy and allocation timed separately (60 most
  expensive), with GAMG work listed per level;
- `3`: as `2`, but V-cycles run without CUDA graphs so their kernels are
  timed individually.

## Notes and differences

- `icoFoam` cases run icoFoam's own momentum equation (stress
  `-laplacian(nu, U)` only, constant `nu`) with the PISO controls of
  `velaPimple`; `velaPimple -case` on an icoFoam case runs pimpleFoam's
  equation instead, which differs slightly on skewed meshes.
- `pRefPoint` selects the cell whose centre is nearest the point.
- The Uy residual in the first iteration of 2D cases is round-off noise in
  both codes (the right-hand side is ~1e-18), so it differs between them.
- fvOptions and MRF: see [fv-options.md](fv-options.md).
- Not yet implemented: other turbulence models, LES,
  mesh motion other than solid-body, velocityComponentLaplacian and
  displacementLaplacian (see [Moving meshes](#moving-meshes)),
  decomposed (multi-GPU) cases. Function objects: see
  [function-objects.md](function-objects.md). See the
  [roadmap](roadmap.md).

## Stress analysis: solidDisplacementFoam

`vela` runs `application solidDisplacementFoam;` cases as OpenFOAM v1912
(`src/solvers/solid_displacement.cpp`): the small-strain displacement `D`
of a linear-elastic solid.
OpenFOAM 13 cases (`solver solidDisplacement;`) run it with that
release's inputs and step; see
[openfoam-versions.md](openfoam-versions.md#soliddisplacement-openfoam-13).

- **Properties**: `constant/mechanicalProperties` with `rho`, `E` and `nu`
  as `{ type uniform; value ...; }` and `planeStress yes/no`;
  `constant/thermalProperties` with `C`, `k`, `alpha` and `thermalStress`.
  E is normalised by rho, so mu, lambda and 3K are per unit density (plane
  stress changes lambda and 3K).
- **Equations**: each time step (or iteration) runs up to
  `stressAnalysis/nCorrectors` correctors until the initial residual of `D`
  is below `stressAnalysis/D`: with thermal stress `ddt(T) =
  laplacian(k/(rho C), T)` first, then `d2dt2(D) = laplacian(2 mu +
  lambda, D) + divSigmaExp (- grad(3K alpha T))`. `divSigmaExp` is
  `div(sigmaD - (2 mu + lambda) grad(D))` with `compactNormalStress yes`,
  otherwise the divergence of the D equation's face flux plus
  `div(sigmaD)`, with `sigmaD = mu twoSymm(grad D) + lambda I tr(grad D)`.
  `d2dt2Schemes` `steadyState` or `Euler`; `div(sigmaD)` `Gauss linear` or
  `Gauss cubic`.
- **tractionDisplacement** patches set their gradient from `traction` and
  `pressure`: `((t - p n)/rho + (2 mu + lambda) snGrad(D) - n.sigmaD)/(2 mu
  + lambda)` (+ `n 3K alpha T/(2 mu + lambda)`).
- **Written**: `D` (and `T`), `sigma = rho sigmaD (- I rho 3K alpha T)` and
  `sigmaEq = sqrt(3/2 |dev(sigma)|^2)`, with `Max sigmaEq` in the log.

On symmetry planes, v1912 takes `sigmaD` from the transformed cell value
in the time loop, but keeps the operator's value in the start-up
`divSigmaExp`; VelaCFD does the same.

Validation (`tests/stressAnalysis/openfoam_validation.sh`): the plateHole
tutorial and six variants (plane strain, a pressure with several
correctors, thermal stress, `d2dt2 Euler`, `compactNormalStress no`, a
restart) match v1912 to about 1e-13 in `D`, `sigma` and `sigmaEq`, each with
a must-fail control (E x 1.001) and a determinism gate.

### solidEquilibriumDisplacementFoam

`application solidEquilibriumDisplacementFoam;` solves for the steady
displacement with a correction field `Dcorr` (read from `0/Dcorr` if
present, otherwise a copy of `D`): each iteration solves
`laplacian(2 mu + lambda, Dcorr) = div(sigmaExp + sigmaD)` with solver
`Dcorr`, then adds `stressAnalysis/accelerationFactor` times `Dcorr` to `D`
and `sigmaD`. `sigmaExp = (lambda - mu) grad(Dcorr) + mu grad(Dcorr)^T +
lambda I tr(grad(Dcorr))`. `tractionDisplacement` patches on `Dcorr` use
`((t - p n)/rho - n.(sigmaD + sigmaExp))/(2 mu + lambda)`. There is no
thermal stress. The divergence (`div((sigmaExp+sigmaD))`) is `Gauss linear`
or `Gauss cubic`, as for solidDisplacementFoam's `div(sigmaD)`: the cubic
form adds OpenFOAM's cubic correction of each tensor row to the linear
face values (zero on boundary faces; meshes with coupled patches are
refused).

Validation: the beamEndLoad tutorial as it is (Gauss cubic gradients and
divergence, 500 iterations) and a Gauss linear variant with nu 0.3 and
accelerationFactor 0.1 match v1912 to about 1e-13; plateHole with Gauss
cubic (compact and non-compact normal stress) to about 1e-13. Each cubic
case also fails when switched to Gauss linear. With plane strain that
variant diverges in v1912 as well, so the gate keeps plane stress.

