# Roadmap

VelaCFD follows the OpenFOAM feature set, one solver family at a time, and
keeps every solver's results comparable with OpenFOAM's. Versions follow
[Semantic Versioning](https://semver.org/); before 1.0 a minor release may
change behaviour. Planned work is tracked in GitHub milestones; this page is
the overview.

## 0.1: incompressible flow (released)

- OpenFOAM case I/O: dictionaries, `constant/polyMesh`, fields (ASCII,
  binary, gzip), time directories that OpenFOAM and ParaView read
  ([io.md](io.md)).
- GPU finite-volume operators and boundary conditions, LDU matrices, PCG,
  PBiCGStab, smoothSolver and GAMG with CUDA-graph V-cycles
  ([numerics.md](numerics.md)).
- `velaSimple` (simpleFoam) and `velaPimple` (pimpleFoam, pisoFoam),
  laminar, k-epsilon and k-omega SST with standard and blended wall
  functions ([solvers.md](solvers.md)).
- Validated against OpenFOAM v1912 on cavity, pitzDaily and
  backwardFacingStep2D. About 18x one OpenFOAM core on a 1M-cell laminar
  pitzDaily on an A100 ([solvers.md](solvers.md#performance)).

## 0.2: trust, speed and the everyday boundary conditions (released)

Trust and usability:

- **One `vela` command.** It reads `application` from `system/controlDict`
  and runs the matching solver (`simpleFoam`, `pimpleFoam`, `pisoFoam`,
  `icoFoam` cases); `vela -help` prints the supported solvers, models,
  boundary conditions and schemes. `velaSimple` and `velaPimple` stay as
  aliases.
- **Loud notices for anything not honoured.** Every setting VelaCFD does not
  apply exactly is reported at start-up as *ignored*, *approximated*,
  *defaulted* or *unread* (a dictionary keyword no code looked at, usually a
  typo or an unsupported option), and anything that would change the answer
  stops the run with a named error instead.
- **OpenFOAM comparison gates with must-fail controls.** Each validation
  case runs OpenFOAM beside VelaCFD and compares fields with a measured
  threshold, and a deliberately perturbed copy must fail the same
  comparison, which proves the gate can see a real difference.
- **Determinism gate.** A case run twice must write byte-identical results
  (VelaCFD has no atomics, so steady and transient runs repeat exactly).

Performance (estimates are shares of a 1M-cell SIMPLE iteration on an A100,
measured with `VELA_PROFILE=2`); the goal is to beat one CPU core clearly
from about 10k cells and keep large-mesh results unchanged:

- Fuse the GAMG levels below about 4,000 cells into one single-block kernel
  (about 7%), skip `empty` patch faces (5-7% on 2D cases), and invert the
  coarsest level on the GPU (about 1.5%).
- Fewer launches in the momentum Gauss-Seidel smoother (about 11%).
- Single-precision GAMG preconditioner inside the double-precision Krylov
  solve: halves the memory traffic of the pressure solve and helps consumer
  GPUs, whose FP64 rate is low.
- The whole pressure solve on the device, with convergence checked by CUDA
  conditional graph nodes instead of a host round trip each iteration, and
  CUDA graphs over more of the SIMPLE/PIMPLE loop.
- Cache the GAMG hierarchy next to `polyMesh` and reuse it when the mesh is
  unchanged, with a prepare-only option.

Boundary conditions and schemes:

- `totalPressure`, `pressureInletOutletVelocity`, `flowRateInletVelocity`,
  `surfaceNormalFixedValue`, `freestream`, `freestreamVelocity`,
  `freestreamPressure`, `uniformFixedValue` with time tables (Function1),
  `fixedMean`, `wedge`, `turbulentIntensityKineticEnergyInlet`,
  `turbulentMixingLengthDissipationRateInlet` and
  `turbulentMixingLengthFrequencyInlet`.
- `vanAlbada` and the `V` (vector-limited) forms of the limited schemes;
  `CrankNicolson` time stepping.

Function objects (`functions` in `controlDict`, written to `postProcessing/`
in OpenFOAM's format): `forces`, `forceCoeffs`, `scalarTransport`,
`solverInfo`/`residuals`, `yPlus` and `wallShearStress`
([function-objects.md](function-objects.md)).

Moved to 0.3: CUDA graphs over the whole SIMPLE/PIMPLE loop, the GAMG
hierarchy cache with a prepare-only option, fewer bytes per cell in the
momentum smoother, and the function objects `probes`, `fieldAverage`,
`surfaceFieldValue` and `fieldMinMax` (these four, with `vorticity` and
`Q`, are now done).

## 0.3: most of OpenFOAM's solver families (released 2026-12-07)

The work planned for 0.3 to 0.6 shipped together in 0.3.0. That covers
periodic and AMI patches, the RAS/LES/DES turbulence models, fvOptions and
MRF, multi-GPU decomposed runs, the compressible solvers (rhoSimpleFoam,
rhoPimpleFoam, rhoCentralFoam, sonicFoam, rhoPorousSimpleFoam), the VOF and
Euler-Euler multiphase solvers, heat transfer with radiation and multi-region
CHT, reacting flow, moving and overset meshes, and adaptive refinement. The
full list is in [CHANGELOG.md](../CHANGELOG.md#030---2026-12-07). `vela -help`
lists what a build supports.

## 0.4: utilities, particles and the rest of the solver families (released 2026-12-08)

Lagrangian particle tracking on the GPU (icoUncoupledKinematicParcelFoam,
DPMFoam, MPPICFoam), dsmcFoam, electrostaticFoam, fireFoam, chemFoam,
thermoFoam, rhoPimpleAdiabaticFoam, sonicLiquidFoam, boundaryFoam, dnsFoam,
shallowWaterFoam, phase change and turbulence in reacting Euler cases, rigid-body
mesh motion, and the case-setup utilities (`vela blockMesh`, `checkMesh`,
`decomposePar`, `reconstructPar`, `topoSet`, `mapFields` and more). The full
list is in [CHANGELOG.md](../CHANGELOG.md#040---2026-12-08).

## 0.5: optimisation, sprays, overset multiphase and parallel refinement (released 2026-12-10)

adjointOptimisationFoam, reactingParcelFoam, sprayFoam, potentialFreeSurfaceFoam
(also on moving meshes), compressibleMultiphaseInterFoam, overInterDyMFoam,
overBuoyantPimpleDyMFoam, rhoReactingBuoyantFoam, coldEngineFoam, mdFoam,
magneticFoam and mhdFoam; wall boiling and population balance in the reacting
Euler solvers; adaptive refinement in decomposed runs; more utilities
(reconstructParMesh, createZeroDirectory, chemkinToFoam, ...). The full list
is in [CHANGELOG.md](../CHANGELOG.md#050---2026-12-10).

## 0.6: films, engines, converters and coded input (released 2026-12-14)

cavitatingFoam, compressibleInterDyMFoam, XiEngineFoam, PDRFoam,
overRhoPimpleDyMFoam, overRhoSimpleFoam, rhoCentralDyMFoam and sonicDyMFoam;
surface films with evaporation in reactingParcelFoam and pyrolysis regions in
fireFoam; mesh importers and exporters for gmsh, Fluent, STAR-CD, ANSYS, KIVA
and more; `#codeStream` and the `coded` function object; expression
boundary conditions and setExprFields. The full list is in
[CHANGELOG.md](../CHANGELOG.md#060---2026-12-14), and every supported
application is listed in [features.md](features.md).

## Toward full OpenFOAM v1912 coverage

The 78 v1912 applications that `vela` runs (as of 0.6.0): simpleFoam, pimpleFoam,
pisoFoam, boundaryFoam, shallowWaterFoam, dnsFoam, icoFoam, nonNewtonianIcoFoam, porousSimpleFoam, SRFSimpleFoam,
SRFPimpleFoam, adjointShapeOptimizationFoam, adjointOptimisationFoam, overSimpleFoam,
overPimpleDyMFoam, scalarTransportFoam, potentialFoam, laplacianFoam,
financialFoam, solidDisplacementFoam, solidEquilibriumDisplacementFoam,
rhoSimpleFoam, rhoPimpleFoam, rhoPorousSimpleFoam, rhoCentralFoam,
sonicFoam, rhoPimpleAdiabaticFoam, sonicLiquidFoam, thermoFoam, buoyantSimpleFoam, buoyantPimpleFoam,
overBuoyantPimpleDyMFoam, overInterDyMFoam,
buoyantBoussinesqSimpleFoam, buoyantBoussinesqPimpleFoam,
chtMultiRegionSimpleFoam, chtMultiRegionFoam, interFoam,
compressibleInterFoam, interPhaseChangeFoam,
interCondensatingEvaporatingFoam, multiphaseInterFoam, compressibleMultiphaseInterFoam, potentialFreeSurfaceFoam, potentialFreeSurfaceDyMFoam, cavitatingFoam, interMixingFoam, interIsoFoam, icoReactingMultiphaseInterFoam, driftFluxFoam,
twoLiquidMixingFoam, twoPhaseEulerFoam, multiphaseEulerFoam,
reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam, reactingFoam,
rhoReactingFoam, rhoReactingBuoyantFoam, fireFoam, chemFoam, XiFoam, XiDyMFoam,
coldEngineFoam, XiEngineFoam, PDRFoam,
icoUncoupledKinematicParcelFoam, DPMFoam, MPPICFoam, reactingParcelFoam,
sprayFoam, dsmcFoam, mdFoam,
mdEquilibrationFoam, electrostaticFoam, mhdFoam, magneticFoam,
compressibleInterDyMFoam, overRhoPimpleDyMFoam, overRhoSimpleFoam,
rhoCentralDyMFoam and sonicDyMFoam.

Still to do, roughly in the order they are planned:

| Family | Remaining v1912 applications | Status |
|---|---|---|
| Lagrangian particles | All v1912 Lagrangian solvers ported (engineFoam, simpleSprayFoam, uncoupledKinematicParcelFoam, reactingHeterogenousParcelFoam, reactingParcelFoam, simpleReactingParcelFoam, sprayFoam, coalChemistryFoam, simpleCoalParcelFoam, MPPICInterFoam, and the moving-mesh variants DPMDyMFoam, MPPICDyMFoam, sprayDyMFoam, icoUncoupledKinematicParcelDyMFoam, uncoupledKinematicParcelDyMFoam) | done |
| Multiphase | MPPICInterFoam (cavitatingFoam, interMixingFoam, interIsoFoam, icoReactingMultiphaseInterFoam, compressibleInterDyMFoam done) | in progress |
| Optimisation | adjointOptimisationFoam (single-run sensitivity maps done: laminar and adjoint Spalart-Allmaras, PtLosses/force/moment, volumetric B-spline and Bezier control-point sensitivities, the shape optimisation loop with steepest descent, conjugate gradient and the BFGS, DBFGS, LBFGS and SR1 quasi-Newton updates, with an optional Armijo line search, averaged primal fields, several adjoint solvers per run, partialVolume and the constrained SQP and constraintProjection updates, multi-point runs with operating-point weights; Bezier shape optimisation to come) | in progress |

Beyond the solvers themselves, full coverage also means the remaining
boundary conditions, function objects and fvOptions of each family, and the
case-setup utilities that cases commonly call (`blockMesh`, `checkMesh`,
`setFields`, `topoSet`, `decomposePar`, `reconstructPar`, `mapFields` and
about a dozen more are done; `snappyHexMesh` is the largest one left).

- `rhoCentralFoam` cases (Kurganov-Tadmor central schemes): inviscid,
  laminar and turbulent (RAS, LES), wedge meshes, the `waveTransmissive`,
  `advective` and `totalTemperature` patches, JANAF thermodynamics, local
  time stepping and the rarefied-gas walls (`maxwellSlipU`,
  `smoluchowskiJumpT`) done; the biconic25-55Run35 tutorial runs but still
  differs by about 6e-8 per step next to the axis of its warped wedge.
- `sonicFoam` cases with the `supersonicFreestream` condition: done,
  validated on the shockTube, forwardStep and prism tutorials.
- `rhoPorousSimpleFoam` cases, pressure-explicit and pressure-implicit
  porosity: done, validated on the angledDuct tutorials.
- `rhoPimpleAdiabaticFoam` cases (isentropic aeroacoustics): done,
  validated on the rutlandVortex2D tutorial.
- `sonicLiquidFoam` cases (compressible liquid): done, validated on the
  decompressionTank tutorial.
- `thermoFoam` cases (energy on a frozen flow): done, validated on the
  flow of the hotRadiationRoom tutorial (v1912 ships no thermoFoam
  tutorial).

## Lagrangian particles

- GPU barycentric particle tracking and `icoUncoupledKinematicParcelFoam`
  cases (kinematic cloud: manual injection, sphere drag, gravity, wall
  rebound, stick and escape, restarts): done; validated parcel by parcel
  on the hopper tutorial (see [lagrangian.md](lagrangian.md)).
- Pair collisions (`pairCollision` with `pairSpringSliderDashpot` and
  `wallLocalSpringSliderDashpot`): done; the hopper tutorial as it is,
  exact early on and statistically after that.
- `DPMFoam` cases (coupled cloud with the carrier volume fraction,
  `localInteraction`, dense drag models, `wallSpringSliderDashpot`): done;
  validated on the Goldschmidt tutorial.
- `MPPICFoam` cases (dual and basic averaging, explicit and implicit
  packing, relaxation damping, stochastic isotropy with OpenFOAM's random
  stream): done; validated on the Goldschmidt and
  column tutorials.
- `patchInjection`, several injectors, `normal` sizes and
  `cellValueSourceCorrection`: done, validated on the MPPICFoam column with
  two patch injectors added.
- `reactingParcelFoam` stage A (one-way reacting multiphase cloud: heat
  transfer, liquid evaporation, NSRDS liquids): done, validated on the
  parcelInBox tutorial.
- Two-way coupled reacting clouds (mass, momentum and enthalpy sources,
  explicit or semi-implicit): done, validated on parcelInBox.
- `sprayFoam` (spray parcels, cone nozzle injection, ReitzDiwakar breakup,
  Bird correction, `cellValueSourceCorrection` for reacting clouds): done,
  validated on aachenBomb with and without chemistry.
- `simpleReactingParcelFoam` (steady clouds, `stochasticDispersionRAS`,
  `general` sizes): done, validated on the verticalChannel physics.
- `coalChemistryFoam` (coal and limestone clouds, devolatilisation, char
  burnout, cloud radiation in P1): done, validated on simplifiedSiwek.
- `simpleCoalParcelFoam` (steady coal cloud with radiation): done,
  validated on a channel with the simplifiedSiwek coal physics.
- Next: more breakup and atomization models (KHRT, TAB, liquid cores).

## Meshing

VelaCFD's own meshers, after `snappyHexMesh` (the OpenFOAM mesher users
expect first). The aim is the strengths of commercial meshers, written from
scratch:

1. **Polyhedral conversion:** turn a tetrahedral (or mixed) mesh into its
   polyhedral dual, as OpenFOAM's `polyDualMesh` does. This gives fewer cells
   and better convergence. `vela polyDualMesh` (identical to OpenFOAM v1912) is
   done.
2. **Poly-hexcore mesher:** hexahedra from an octree in the volume,
   polyhedra in the transition to the walls, and prism layers on them. This is
   our own design, in the spirit of Fluent's Mosaic meshing. Design and
   status: [meshing.md](meshing.md#poly-hexcore-mesher). `vela
   polyHexcoreMesh` (experimental) builds the octree core and cut-cell walls;
   prism layers are next.
3. **Tetrahedral meshing with prism inflation**, for complex CAD. It will be
   our own code or a permissively licensed library, never a GPL or AGPL one,
   so the dual licence is kept.
4. **Surface wrapping** for dirty or leaky CAD: build a closed, meshable
   surface first.

Parts of these suit the GPU and will run there: octree refinement and
point-in-surface tests, projection to the surface, quality checks, and
smoothing.

## Release cadence

A minor release is cut when a meaningful batch of work has landed on
`main`, roughly every one to two days while development is this active.
Each release's notes open with a highlights summary grouped by area, and
the detailed entries come from the `changelog.d/` fragments (see
[releasing.md](maintainers/releasing.md)).

## Later

- The OpenFOAM Foundation case dialect (`foamRun -solver
  incompressibleFluid`, `momentumTransport`, `physicalProperties`,
  `fvConstraints`) beside the ESI one.
- Prebuilt Windows binaries (Linux packages and container images are
  published with each release from 0.8.0, see [install.md](install.md)).
- Benchmarks against OpenFOAM on all cores of a CPU node, with median
  step times over a fixed window.
