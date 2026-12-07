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

## 0.3: periodic flows, turbulence, sources and multi-GPU

- The 0.2 items listed above as moved.
- `cyclic` and `cyclicAMI` patches (done: ghost-cell coupling, translational
  and rotational, validated against OpenFOAM v1912 on periodic channel and
  duct cases and on the pipeCyclic tutorial with cyclic, matching and
  non-matching cyclicAMI sides), and `cyclicACMI` (validated on the
  oscillatingInletACMI2D tutorial with a static mesh, laminar and
  k-epsilon) and `cyclicPeriodicAMI` (translational period, validated on
  oscillatingInletPeriodicAMI2D with the inlet block offset; rotational
  period, validated on a sliding rotor/stator sector and on
  annularCombustorTurbine's mesh).
- RAS: realizable k-epsilon, Spalart-Allmaras, k-omega SST
  Langtry-Menter (transition); Reynolds-stress models LRR and SSG.
- LES and hybrid: Smagorinsky, WALE, kEqn, dynamicKEqn, dynamicLagrangian, DeardorffDiffStress, DDES and IDDES (Spalart-Allmaras
  and k-omega SST based), with `pimpleFoam`.
- Generalised Newtonian viscosity models.
- `fvOptions`/`fvConstraints`: explicit porosity, actuator disk, rotor disk,
  mean velocity force, velocity limit and damping, semi-implicit sources,
  fixed-value constraints; MRF. Done ([fv-options.md](fv-options.md));
  `rotorDisk` `targetCoeffTrim` remains.
- `codedFixedValue` and `codedMixed` boundary conditions and coded fvOptions
  sources, compiled at run time against a subset of the OpenFOAM interface.
  Done ([coded.md](coded.md)); `codeDict` code and `codedMixed`-style
  conditions beyond these remain.
- The motorBike tutorial as the flagship validation case.
- Multi-GPU domain decomposition with CUDA-aware MPI, reading `decomposePar`
  cases (`processor*` directories) and writing them back (done for
  incompressible cases, validated against OpenFOAM `-parallel`; see
  [parallel.md](parallel.md)).

## 0.4: compressible steady and transient flow

- `rhoSimpleFoam` and `rhoPimpleFoam` cases: `hePsiThermo` and
  `heRhoThermo`, perfect gas, constant and Sutherland transport, constant
  heat capacity, liquid properties, the transonic formulation. Laminar
  flow done and validated against OpenFOAM v1912
  ([compressible.md](compressible.md)), with kEpsilon and kOmegaSST; other
  compressible RAS models, MRF, fvOptions, liquid properties and the
  compressible pressure and mass-flow conditions remain.
- `limitTemperature` and `externalWallHeatFluxTemperature`.

## 0.5: two-phase flow (VOF)

- Done: laminar `interFoam` cases with MULES and semi-implicit MULES, alpha
  sub-cycling, interface compression, surface tension and `p_rgh` with
  gravity, validated against OpenFOAM on damBreak (see multiphase.md).
- Done: contact angle (`constantAlphaContactAngle`), turbulence in
  two-phase cases, local time stepping, and fvOptions.
- Done: local time stepping with turbulence, and decomposed two-phase runs.
- Done: laminar `compressibleInterFoam` cases (per-phase thermo with
  `perfectFluid` and `rPolynomial` liquids, temperature equation,
  compressible `p_rgh`), validated against OpenFOAM on depthCharge2D/3D.
- Done: `interPhaseChangeFoam` cases (Kunz, Merkle and SchnerrSauer
  cavitation), validated against OpenFOAM on a boiling-tank case (the
  cavitatingBullet tutorial diverges in OpenFOAM on CI-sized meshes).
- Done: `interCondensatingEvaporatingFoam` cases (temperature-driven
  condensation and evaporation, constant model), validated against OpenFOAM
  on the condensatingVessel tutorial.
- Done: laminar `multiphaseInterFoam` cases (any number of phases,
  pairwise surface tension and contact angles), validated against OpenFOAM on damBreak4phase.
- Done: turbulence (RAS/LES on the mixture) for `compressibleInterFoam`,
  `interPhaseChangeFoam` and `multiphaseInterFoam`.
- Done: `driftFluxFoam` cases (settling of a dispersed phase: simple and
  general relative velocity, plastic, BinghamPlastic and slurry mixture
  viscosity, kEpsilon and buoyantKEpsilon), validated against OpenFOAM on
  the dahl tutorial.
- Done: `twoLiquidMixingFoam` cases (two miscible liquids), validated
  against OpenFOAM on the lockExchange tutorial.
- Done: `twoPhaseEulerFoam` cases (Euler-Euler, two compressible
  phases: SchillerNaumann and segregated drag, constant virtual mass,
  Ranz-Marshall heat transfer, linear blending, MRF, semi-implicit
  fvOptions sources, RAS `kEpsilon` and `mixtureKEpsilon` and LES
  `Smagorinsky`, `SmagorinskyZhang`, `continuousGasKEqn` and `NicenoKEqn`
  phase turbulence, the IATE diameter, the phasePressure and
  kineticTheory particle phases with Ergun/Wen-Yu drag, lift, wall
  lubrication and turbulent dispersion), validated against
  OpenFOAM on the laminar, RAS and LES bubbleColumn, bubbleColumnIATE and
  laminar and RAS fluidisedBed tutorials and on bubble columns with each
  interfacial force switched on.
- Done: `reactingTwoPhaseEulerFoam` cases (basicTwoPhaseSystem, pure
  laminar phases; reactingEulerFoam's blending, momentum, energy and
  pressure algorithm), validated against OpenFOAM on the laminar
  bubbleColumn tutorial. Next: phase turbulence, lift, wall lubrication,
  turbulent dispersion, MRF and fvOptions in this mode, then
  `reactingMultiphaseEulerFoam`.
- Done: laminar `multiphaseEulerFoam` cases (v1912's N-phase
  incompressible Euler-Euler solver: eight drag models and blending,
  virtual mass, surface tension, interface compression, contact angles,
  MRF), validated against OpenFOAM on the bubbleColumn, damBreak4phase and
  mixerVessel2D tutorials.
- Next: fvOptions and `transonic` for `compressibleInterFoam`; the
  `twoPhaseTransport` per-phase models.
- Next: MRF (needs a working reference: OpenFOAM v1912's
  interFoam diverges on its MRF tutorial).
- Waves: wave inlet conditions and wave makers.
- Mesh motion: solid-body motion of `pimpleFoam` cases done (rotating,
  linear and oscillating linear motion, sliding `cyclicAMI`); next
  `displacementLaplacian`, more motion functions, six-degree-of-freedom
  motion, moving meshes in the other solvers and Laplacian motion in
  decomposed runs (solid-body motion runs decomposed),
  adaptive mesh refinement, and ACMI patches.

## 0.6: high-speed compressible flow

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

## Later

- Heat transfer and buoyancy: `buoyantSimpleFoam`, `buoyantPimpleFoam`
  and the Boussinesq variants are done (see
  [heat-transfer.md](heat-transfer.md)), with P1, fvDOM, viewFactor and
  solarLoad radiation; next solarLoad's reflected rays,
  `nutUWallFunction` and `lumpedMassWallTemperature`.
- Conjugate heat transfer (`chtMultiRegionSimpleFoam`,
  `chtMultiRegionFoam`, see [multi-region.md](multi-region.md)): solid
  and fluid regions, their coupling (with contact-resistance layers) and
  their fvOptions (heat sources, Joule heating, `constantHeatTransfer`
  between overlapping regions), decomposed runs, P1, fvDOM and viewFactor
  radiation in fluid regions and radiative coupled walls done; next
  the other `interRegion` options.
- Many small cases on one GPU at once, for parameter sweeps and
  optimisation.
- The OpenFOAM Foundation case dialect (`foamRun -solver
  incompressibleFluid`, `momentumTransport`, `physicalProperties`,
  `fvConstraints`) beside the ESI one.
- Prebuilt Linux and Windows binaries and a container image.
- Benchmarks against OpenFOAM on all cores of a CPU node, with median
  step times over a fixed window.
