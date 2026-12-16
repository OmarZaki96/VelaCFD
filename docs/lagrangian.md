# Lagrangian particle tracking

VelaCFD tracks particle clouds on the GPU with OpenFOAM's barycentric
algorithm: every parcel carries its barycentric coordinates in one tet of
its cell (cell centre, face base point and two face points, with the face
base points of `polyMeshTetDecomposition`), and moves through tets, faces
and cells exactly as OpenFOAM v1912's `particle::trackToFace` does. One
device thread moves one parcel over the whole time step; only the cloud
summary and patch statistics are copied back to the host.

| VelaCFD | OpenFOAM | Status |
|---|---|---|
| `velaIcoUncoupledKinematicParcel`, `vela` | `icoUncoupledKinematicParcelFoam` | done, with `pairCollision`; validated on the hopper tutorial |
| `velaDPM`, `vela` | `DPMFoam` | done (laminar, RAS or LES continuous phase); validated on the Goldschmidt tutorial |
| `velaMPPIC`, `vela` | `MPPICFoam` | done (laminar, RAS or LES continuous phase); validated on the Goldschmidt and column tutorials and the column with patch injectors and a kEqn LES carrier |
| `vela` | `reactingParcelFoam` | in progress: one- or two-way coupled reacting multiphase cloud with heat transfer and evaporation (liquids H2O, C7H16), kinematic surface films; validated on the parcelInBox and rivuletPanel tutorials |
| `vela` | `sprayFoam` | two-way coupled spray (cone nozzle injection, evaporation, Bird correction, ReitzDiwakar breakup) with chemistry and PaSR combustion; validated on the aachenBomb tutorial |

```bash
vela -case hopperInitialState              # application icoUncoupledKinematicParcelFoam
velaIcoUncoupledKinematicParcel -case c -cloud myCloud
vela -case Goldschmidt                     # application DPMFoam
vela -case column                          # application MPPICFoam
vela -case parcelInBox                     # application reactingParcelFoam
vela -case aachenBomb                      # application sprayFoam
```

## icoUncoupledKinematicParcelFoam cases

The carrier (`U`, `rho = rhoInf` and `mu = nu rhoInf` from
`constant/transportProperties`) is read once and frozen; the cloud
`constant/<cloud>Properties` (default `kinematicCloud`, `-cloud <name>`)
moves through it. Supported:

- `solution`: `active`, `transient yes`, `maxCo` (a parcel moves at most
  `maxCo` cell lengths, `cbrt(V)`, per sub-step), `interpolationSchemes`
  `cell` and `cellPoint` for `rho`, `U` and `mu` (cellPoint takes point
  values with volPointInterpolation's inverse-distance weights: cells
  around interior points, proper-patch boundary faces around boundary
  points), `integrationSchemes` `Euler` and `analytical`;
- `constantProperties`: `rho0`, `rhoMin` (`youngsModulus` and
  `poissonsRatio` are only used by collision models);
- `particleForces`: `sphereDrag` (implicit), the dense-suspension drag
  models `WenYuDrag`, `ErgunWenYuDrag` and `PlessisMasliyahDrag` (with the
  carrier volume fraction `alphac` of DPMFoam), and `gravity`;
- `injectionModels`: any number of `manualInjection` (a positions file)
  and `patchInjection` (random points on a patch: `parcelsPerSecond`,
  `duration`, a `constant` `flowRateProfile`, patches of triangles and
  quadrilaterals) models, with `fixedValue` or `normal` sizes and
  `parcelBasisType fixed`, `number` or `mass`. The models run in
  dictionary order and draw from the cloud's random numbers (OpenFOAM's
  generator, seed 0, on the host, in OpenFOAM's order). Parcels are placed
  with `particle::locate` from their cell centre and move over their share
  of the injection step first, each with its own time, as in OpenFOAM;
- `solution cellValueSourceCorrection on` (coupled clouds): the carrier
  velocity a parcel sees includes the momentum the parcels before it gave
  its cell this step. That makes the parcels' moves depend on each other
  in order, so with it on VelaCFD moves them one after the other in a
  single device thread (exact, but not parallel);
- `patchInteractionModel`: `standardWallInteraction` (`rebound` with `e`
  and `mu`, `stick`, `escape`, `none`), `localInteraction` (the same per
  patch, patches matched by name or regular expression) or `none`; parcels
  reaching a non-wall patch without a rule leave the domain, as in
  OpenFOAM (and are counted as escaped by the system even when a local
  rule rebounds them, as OpenFOAM does);
- `solution coupled yes` (two-way coupling, used by DPMFoam): the momentum
  each parcel gives the carrier (`UTrans`) and its implicit coefficient
  (`UCoeff`) per cell, `sourceTerms schemes U semiImplicit` or `explicit`
  with a relaxation coefficient; both are written as OpenFOAM does
  (`kinematicCloud:UTrans`, `kinematicCloud:UCoeff`);
- `collisionModel` `none` or `pairCollision` (soft-sphere DEM, below);
- `dispersionModel`, `surfaceFilmModel` and `stochasticCollisionModel`
  `none`;
- restarts: the cloud of the start time (`lagrangian/<cloud>/coordinates`
  and the parcel fields, `uniform/lagrangian/<cloud>/` particle count,
  injection and patch-interaction state) is read back, and VelaCFD writes
  the same files OpenFOAM does (the collision fields `f`, `torque`,
  `angularMomentum` and the collision records included), so either code
  can continue the other's run.

cellPoint interpolation of a vector carrier field applies volPointInterpolation's
point constraints: on symmetry and symmetryPlane patches a point value is
replaced by the mean of itself and its mirror image, and the points on the
edges between those and other patches take the combined constraint.

Refused by name (`unsupported [...]`): steady clouds,
other forces, injection models, size distributions and interaction models,
`cloudFunctions`, other collision models, clouds that reach
wedge or cyclic patches, cellPoint interpolation of `U` on meshes
with wedge patches and the pre-v1706 `positions`-only cloud format.

Decomposed runs (`-parallel`) follow v1912's parallel clouds: a parcel that
reaches a processor boundary finishes its step on the neighbouring
processor (parcels pass on in ascending neighbour order until none is left
moving), each processor draws from its own random numbers (seeded with
its processor number), and the draws OpenFOAM makes on the master (cone
directions, patch injection areas, the injection-count draw) are shared.
A parcel injected at a point belongs to the highest-numbered processor
that finds its cell. `cellPoint` interpolation adds the contributions of
every processor to the points they share. The cloud summary and the
spray penetration are those of the whole cloud. Pair collisions and MPPIC
clouds are refused in decomposed runs for now, and so are
`processorCyclic` patches. The gate case `aachenBombSpray` in
`tests/parallel/parallel_validation.sh` compares a decomposed sprayFoam run
parcel by parcel with OpenFOAM's on every processor.

## Particle collisions (pairCollision)

`collisionModel pairCollision` is OpenFOAM v1912's soft-sphere model:
each time step is split into move-collide sub-cycles (as many as the
stiffest contact needs, from `collisionResolutionSteps`, the largest
speed and the smallest parcel), each a half-step velocity update, a
straight-line move, the contact forces and a second half-step. Supported:

- pair model `pairSpringSliderDashpot` (Hertzian spring, dashpot `alpha`
  and `b`, Coulomb slider `mu`, `useEquivalentSize`/`volumeFactor`,
  `forceRampTime`);
- wall models `wallLocalSpringSliderDashpot` (properties per wall patch)
  and `wallSpringSliderDashpot` (one set for every wall); wall contacts are found on the wall faces near the parcel's cell,
  split into flat and sharp (edge, corner) contacts as in OpenFOAM;
- the tangential overlaps of every contact are kept between steps
  (collision records, written and read back on restarts), and parcels
  carry `f`, `angularMomentum` and `torque`; the log adds the rotational
  kinetic energy.

One device thread handles one parcel and sums all its contact forces;
each pair is evaluated from both sides with exactly opposite results. The
cells near each cell (within `maxInteractionDistance`) and the wall faces
near each cell are listed once at start-up. A parcel keeps at most 24
pair and 12 wall contacts; more stops the run with a message.

Refused: other pair and wall models, cohesion between parcels, a `U`
field name other than the solver's carrier velocity (`U`, or `U.air` in
DPMFoam), and meshes with cyclic or processor patches (no referred
particles yet).

## DPMFoam cases

The continuous phase (`continuousPhase` in `constant/transportProperties`,
e.g. `air`: fields `U.air`, `phi.air`, `p`, density `rho.air` and a
Newtonian `nu`) carries one coupled kinematic cloud. Each time step follows
OpenFOAM v1912's DPMFoam:

1. the cloud moves (drag with the carrier volume fraction of the previous
   step, collisions, patch interactions) and collects its momentum sources;
2. the carrier volume fraction becomes `alpha.air = max(1 - theta,
   1 - alphaMax)`, `theta` being the parcel volume per cell volume;
3. PIMPLE on the continuous phase: `ddt(alphac, Uc) + div(alphac phic, Uc)
   - Sp(ddt(alphac) + div(alphac phic), Uc)` plus the stress
   `-div(alphac nuEff dev2(T(grad Uc))) - laplacian(alphac nuEff, Uc)` equals the
   implicit part of the cloud source over `rhoc`; the explicit part of the
   cloud source and gravity enter as face forces (`phicForces`), and the
   pressure equation is `laplacian(alphacf rAUcf, p) == ddt(alphac) +
   div(alphacf phiHbyA)`.

`interstitialInletVelocity` (inlet velocity divided by the patch volume
fraction) is available for the inlets. `alpha.air`, `rho.air`, `mu.air`
and the cloud's source fields are written at write times.

The continuous phase's momentum transport model comes from
`constant/turbulenceProperties.<phase>`: laminar Stokes, or any RAS or LES
model VelaCFD runs for compressible flow (validated with `kEqn`), as a phase model (OpenFOAM's
`PhaseIncompressibleTurbulenceModel`): the volume fraction takes the place
of the density (`ddt(alphac, k) + div(alphaPhi.air, k) -
laplacian(alphac DkEff, k)`), `divU` is `div(phi.air)`, the fields are
`k.air`, `nut.air`, ... and `nuEff = nut + nu`. As in DPMFoam the model is
corrected after the pressure correctors of the final outer corrector and
never validated (`nut` keeps its file values until the first correction).
The cloud's drag still sees the laminar viscosity (`mu.air = rho.air nu`).

Refused: time schemes other than Euler, `adjustTimeStep`,
coupled (cyclic) patches and `-parallel`; MRF zones and `fvOptions` are
ignored with a notice (DPMFoam has none).

## MPPICFoam cases

MPPICFoam is DPMFoam with an MPPIC cloud (`basicKinematicMPPICCloud`): no
collision model; instead, after the parcels have moved, the cloud's
sub-models correct their velocities from averages of the parcels around
them, as OpenFOAM v1912's `MPPICCloud::motion` does:

- `averagingMethod` (in `solution`): `basic` (cell values) or `dual` (cell
  and point values, each parcel weighted by its barycentric coordinates).
  The averages (volume fraction, Sauter radius, density, mean velocity,
  velocity variance, collision frequency) are summed per cell and point
  in parcel order, one thread per cell or point, so they round as
  OpenFOAM's sequential sums do;
- `dampingModel`: `none` or `relaxation` (towards the mean velocity over
  the `isotropic`, `nonEquilibrium` or `equilibrium` time scale); the
  correction is computed without moving, then the parcels move by it;
- `packingModel`: `none`, `explicit` (the gradient of the
  `HarrisCrighton` particle stress where a parcel moves up the
  volume-fraction gradient, limited by `noCorrectionLimiting`, `absolute`
  or `relative`) or `implicit` (a diffusion equation for the volume
  fraction, with gravity and limiting against the mean parcel flux,
  solved with the carrier's finite-volume operators and its
  `<cloud>:alpha` entry of `fvSolution`; its flux moves the parcels);
- `isotropyModel`: `none` or `stochastic` (velocities redrawn about the
  mean, then rescaled so the mean and variance are kept). The random
  numbers are OpenFOAM's: its 48-bit generator and its conversion to
  doubles, drawn on the host in parcel order, so a VelaCFD run draws the
  same numbers as OpenFOAM's for the same parcels (restarts reseed it, as
  OpenFOAM does).

Parcels write `UCorrect` and read it back on restart. Refused: the
`Lun` and `exponential` particle stress models, the explicit packing model
with `basic` averaging and steady clouds.

The MPPICFoam `injectionChannel` tutorial cannot serve as a reference: in
OpenFOAM v1912 its carrier diverges within three steps even with no
parcels and any time step. Patch injection is validated instead on the
column tutorial with two `patchInjection` models added (below).

The MPPICFoam `cyclone` tutorial (snappyHexMesh mesh, kEqn LES carrier)
cannot either. The Debian OpenFOAM v1912 build's `fvc::reconstruct`
aliases its result with its input (`inv(T) & v` writes into `v` while
reading it), which on polyhedral cells gives carrier velocities of up to
4 km/s in alternate cells from the first step; parcels then cross dozens of
cells per step and OpenFOAM's own run stalls within ten steps. With
`VELA_EMULATE_V1912_ALIASING=tensor` VelaCFD reproduces that defect (validation
only) and matches the first step of the cyclone to 1e-13; without it
VelaCFD runs the case with the correct reconstruction. The carrier
turbulence model is validated on the column instead (below).

## reactingParcelFoam cases

reactingParcelFoam solves a compressible reacting carrier (`heRhoThermo`
with a multi-component mixture: `janaf`/`sutherland`/`perfectGas` or
`hPolynomial`/`polynomial`/`icoPolynomial` species; reactingFoam's species
equations and chemistry) on `p_rgh` with gravity, as OpenFOAM v1912's
reactingParcelFoam: the cloud evolves first, in the carrier of the previous
step, then `rhoEqn` (one outer corrector), the PIMPLE outer correctors and
`rho = thermo.rho()`. The p_rgh equation sets no reference level (closed
boxes are singular, as in OpenFOAM) and applies the pressure limits after
the continuity equation.

The cloud (`reactingCloud1`, or `-cloud <name>`) is a
`ReactingMultiphaseCloud`:

- parcels carry their temperature `T`, heat capacity `Cp`, injected mass
  `mass0` and mass fractions (`Ygas`, `Yliquid`, `Ysolid` and
  `Y<name><state>`, e.g. `YH2O(l)`); all are written and read on restart,
  as is the phase-change mass of `<cloud>OutputProperties`;
- `compositionModel singleMixtureFraction`, the
  liquids from `thermophysicalProperties` (`liquids`; H2O and C7H16 with
  OpenFOAM's NSRDS coefficients, per-liquid overrides);
- `heatTransferModel RanzMarshall` (with or without `BirdCorrection`), Euler or
  analytical integration of `T`;
- `phaseChangeModel liquidEvaporation` or `liquidEvaporationBoil`, with
  `enthalpyTransfer latentHeat` or `enthalpyDifference`;
- carrier `T`, `Cp`, `kappa`, `p`, `rho` and `thermo:mu` interpolated with
  `cell` (U also `cellPoint`); `uniform`, `normal` or `fixedValue` sizes;
- two-way coupling (`coupled yes`): each parcel's evaporated mass (per
  carrier specie), momentum and sensible enthalpy go to the carrier as
  OpenFOAM's `rhoTrans_<specie>`, `UTrans`/`UCoeff` and `hsTrans`/`hsCoeff`
  (written to the time directories, zero when one-way), entering `rhoEqn`
  and the p_rgh equation (`Srho`), the momentum (`SU`), species (`SYi`) and
  energy (`Sh`) equations, each with its `explicit` or `semiImplicit`
  scheme and relaxation coefficient from `sourceTerms`. A parcel that falls
  below `minParcelMass` gives its whole mass, momentum and enthalpy to the
  carrier.

- `cellValueSourceCorrection on` (coupled clouds): once a parcel's cell
  has received evaporated mass in this step, the parcel sees the carrier
  density, velocity, heat capacity and temperature with the sources so far
  mixed in (OpenFOAM's ReactingParcel correction; the parcels then move one
  after the other).

Not yet: cloud radiation, devolatilisation and surface reactions, parcels
hitting a surface film.

An inactive cloud (`solution { active no; }`) is read no further, as in
OpenFOAM. With `solvePrimaryRegion no` in `PIMPLE` only the cloud and the
surface film are solved; the gas stays as read.

### Surface films

A liquid film on walls (`constant/surfaceFilmProperties`, OpenFOAM v1912's
`regionModels::surfaceFilmModels`) evolves after the cloud in each time
step, on its own region mesh: a single layer of cells made by
`extrudeToRegionMesh` from the wall patches, each cell coupled through a
`mappedWall` patch (`sampleMode nearestPatchFace`) to the primary face it
was extruded from. Supported so far:

- `surfaceFilmModel kinematicSingleLayer`: film continuity, momentum with
  the film's own pressure (primary `p` minus the surface tension term
  `laplacian(sigma, delta)`, the hydrostatic pressure of the wall-normal
  gravity) and gravity along the wall, and the thickness equation, with
  `PISO { momentumPredictor; nOuterCorr; nCorr; nNonOrthCorr; }` and
  `deltaCoLimit` from `system/<region>/fvSolution`. The time step adapts to
  the larger of the gas and the film Courant numbers (`adjustTimeStep`);
- `filmThermoModel constant` (`rho0`, `mu0`, `sigma0`);
- `surfaceFilmModel thermoSingleLayer`: also the film energy (sensible
  enthalpy `hf`, temperature `Tf` with `Tmin`/`Tmax`), `filmThermoModel
  liquid` and `filmViscosityModel liquid` (the primary
  `thermophysicalProperties` liquid, `useReferenceValues`), `deltaWet` or
  `hydrophilic` wetting, `constant` heat transfer coefficients to the gas
  and the wall, no radiation;
- `phaseChangeModel standardPhaseChange` (thermo films; `deltaMin`, `L`,
  `TbFactor`, `YInfZero`): evaporation into the gas next to the wall by a
  laminar Sherwood-number correlation over the length `L` (the vapour is
  the gas specie named as the film liquid), or boiling above the boiling
  point, down to a film of thickness `deltaMin`. The vapour enters the gas
  continuity, pressure, vapour specie and energy equations (with the
  film's sensible enthalpy, as OpenFOAM does), and pushes back on the film
  (vapour recoil pressure);
- the gas wall functions of the film patch `nutkFilmWallFunction` (`B`,
  `yPlusCrit`) and `alphatFilmWallFunction` (`B`, `yPlusCrit`, `Cmu`,
  `kappa`, `Prt`): the momentum and thermal log laws blown by the film's
  evaporated mass (zero without phase change);
- `turbulence laminar` (`Cf`: surface shear against the gas next to the
  wall, wall shear `mu/(delta/3)` limited to 5000);
- film inlet conditions: `inclinedFilmNusseltHeight` (`deltaf`) and
  `inclinedFilmNusseltInletVelocity` (`Uf`) set the thickness and velocity
  of a Nusselt film of mass flow per width `GammaMean + a sin(omega 2 pi d)`
  (`Function1`s of time, `d` the distance along the inlet) under the
  gravity along the wall, from the film's own density and viscosity next to
  the inlet; `filmHeightInletVelocity` (`Uf`; `phi`, `rho`, `deltaf`) turns
  the film flux through the inlet into a normal velocity,
  `phi/(rho magSf deltaf)`. As in v1912 they update when the film builds its
  momentum and thickness equations and evaluates `Uf`, and the default
  `rho` is the gas density next to the wall (`rho rhof` takes the film's);
- forces `thermocapillary`, `contactAngle` (`Ccf`, `theta`) and
  `distributionContactAngle` (a `normal` distribution of angles drawn per
  cell and boundary face with OpenFOAM's random sequence);
- `snGrad` and laplacian schemes `orthogonal` or `uncorrected`, `Euler`
  time derivatives, `linear` interpolation;
- `Tf` `inletOutlet` on the film's open patches, and `mappedField` from a
  fireFoam pyrolysis region's `T` on the coupled patch (see
  [fireFoam](fire.md#surface-film-on-the-panel));
- restart from a written time (`deltaf`, `Uf` and the flux `phi`).

The film writes `deltaf`, `Uf`, `phi`, `alpha`, `rhof`, `muf`, `sigmaf`,
`contactAngle:contactForce` (a thermo film also `Tf`, `Cp`, `kappa`) and
`uniform/regionModels/<region>/<region>OutputProperties` (`addedMassTotal`,
the `standardPhaseChange` `phaseChangeMass` and the `transferModelList`
`massTransferred`, read back on restart). It samples the gas `U`, `p`,
`rho` (and `T`, `thermo:mu` and the vapour) next to the wall and gives
back only the evaporated mass. Refused for now: other film
models, injection and transfer models, other phase change models, film radiation, other
film turbulence models and forces, `zeroForcePatches`, more than one
coupled patch and decomposed runs.

The gate `tests/film/film_validation.sh` runs the rivuletPanel tutorial
(0.005 s, and a restart from OpenFOAM's 0.0025 s output), kinematic and
with a thermo film entering warmer than the gas, and an evaporating film
with the gas solved (laminar, and kEpsilon with the film wall
functions), against OpenFOAM: the film fields agree to ~1e-7 of
their largest values (the evaporating case and its gas to ~1e-9), the time
steps are the same.

## sprayFoam cases

sprayFoam solves a compressible reacting carrier (`hePsiThermo` with a
multi-component mixture) with reactingFoam's pressure equation, as
OpenFOAM v1912's sprayFoam: the spray evolves first, then `rhoEqn`, the
PIMPLE correctors (momentum with `rho g` and the cloud's momentum source,
species, energy with `rho (U & g)`, pressure with the cloud's mass source
added after the Laplacian, `rho` clipped to `rhoMin`/`rhoMax` and relaxed,
no pressure limits) and `rho = thermo.rho()`.

The cloud (`sprayCloud`) is a two-way coupled `SprayCloud` of one liquid
phase (the reacting cloud of reactingParcelFoam, above, with the spray
parcel state):

- `coneNozzleInjection` (`injectionMethod disc` or `point`, `flowType
  constantVelocity` or `flowRateAndDischarge`),
  with a `table` flow rate profile, `RosinRammler` (or `uniform`, `normal`,
  `fixedValue`) sizes and OpenFOAM's random stream; the liquid density of
  the injected parcels and the parcel count `nParticle` from the injected
  mass, as OpenFOAM;
- `injectedParticleInjection` (`cloud`, `positionOffset`,
  `ignoreOutOfBounds`; parcel basis `fixed`): replays an injectedParticle
  cloud (the output of the `extractEulerianParticles` function object, in
  the start-time directory, `coordinates` or the older `positions` form)
  one parcel per particle at its recorded time, position, velocity and
  diameter, as the vofToLagrangian tutorials. As v1912, a particle's volume
  is `d^3 pi/16`, `massTotal` becomes that volume total times `rho0`, the
  average parcel mass counts the particles before the last time only, and
  reading the cloud sets the particle-id counter to its `particleCount`.
  The particle lists are written with the cloud and read back on restart.
  Not in decomposed runs yet;
- `injectedParticleDistributionInjection` (`cloud`, `positionOffset`,
  `binWidth`, `parcelsPerInjector`, `resampleSize`,
  `applyDistributionMassTotal`): one injector per tag of an injectedParticle
  cloud (tags with one particle, or all at one time, are dropped), each
  injecting at its mean volume flow rate between its first and last
  particle, at `resampleSize` positions and velocities drawn from its
  particles and with diameters from a piecewise-linear distribution of its
  particles binned by `binWidth`, OpenFOAM's random stream throughout
  (vofToLagrangian/lagrangianDistributionInjection). A restart is refused:
  v1912 cannot read back the size distributions it writes. Not in
  decomposed runs yet;
- each step the parcel's liquid properties (Cp, density, surface tension,
  viscosity) at its temperature and pressure, the boiling-point limit of
  the temperature, the diameter rescaled with the density change;
- `breakupModel none` or `ReitzDiwakar` (bag and stripping breakup;
  `atomizationModel none`);
- every spray field (`d0`, `position0`, `sigma`, `mu`, `liquidCore`,
  `KHindex`, `y`, `yDot`, `tc`, `ms`, `injector`, `tMom`, `user`) written
  and read on restart, the cloud summary with D10, D32, Dmax and the liquid
  penetration.

Not yet: `flowType pressureDrivenVelocity`, atomization models (`liquidCore`
parcels), the KHRT, TAB, ETAB, Pilch-Erdman and Schmehl breakup models, `stochasticCollision`, the other
injection models of SprayCloud and the CHEMKIN reader (convert the
tutorial's `chemkin/` files with `chemkinToFoam` and set `chemistryReader
foamChemistryReader`).

## Validation

`tests/lagrangian/kinematic_validation.sh <build-dir>` runs OpenFOAM v1912
and VelaCFD on the hopperInitialState tutorial (3300 parcels) with the
collision model off and compares every parcel, matched by `origId`
(position, velocity, diameter, age), and the cloud summary of every time
step:

- walls rebounding the parcels, to 0.25 s;
- a moving carrier with noSlip walls (so cellPoint point values vary),
  side walls as a plain patch (parcels escape), cellPoint `rho` and
  analytical integration, to 0.1 s;
- `stick` walls, to 0.2 s;
- the second case restarted from OpenFOAM's 0.05 s output.

`tests/lagrangian/collision_validation.sh <build-dir>` runs the tutorial
as it is (pairCollision, 3300 glass beads falling into the hopper and
settling, to 0.25 s). Granular flow is chaotic: round-off differences
(the order in which a parcel's contact forces are summed differs from
OpenFOAM's octree order) grow until single parcels go their own way, so
the check has two parts:

- early on, parcel by parcel: every parcel's position and velocity must
  match OpenFOAM's at 0.02 s to 1e-9 (relative), and the cloud summary
  (sub-cycles, momentum, kinetic and rotational energy) of each step until
  then to 1e-9 (on the CPU backend both match to the last digit);
- restarts: OpenFOAM continues VelaCFD's 0.02 s output (parcels and
  collision records) and must reproduce VelaCFD's own next 100 steps to
  1e-9;
- the rest statistically, at 0.05, 0.1, 0.15, 0.2 and 0.25 s: parcel
  count, mean and spread of the positions, height quantiles, mean speed
  and kinetic energy. OpenFOAM is run twice more with the particle density
  changed by 1e-9 (up and down); the largest difference between those
  runs and the reference is OpenFOAM's own scatter, and VelaCFD must stay
  within three times that scatter plus a small floor (a quarter of the
  parcel diameter for lengths, 1% of the mean speed for velocities).

A must-fail control (the pair friction coefficient changed from 0.52 to
0.3) has to fall outside the bands.

The cloud has no random numbers here, so the comparison is to round-off:
on the CPU backend every written parcel file is text-identical to
OpenFOAM's. A must-fail control (particle density changed by 0.1%) has to
be detected. Clouds that draw random numbers use OpenFOAM's generator in
OpenFOAM's order, so they can be compared parcel by parcel too; where the
flow is chaotic or the models switch (collisions, MPPIC packing), only the
first steps match parcel by parcel and the rest is compared statistically
against several OpenFOAM runs.

`tests/lagrangian/reacting_validation.sh <build-dir>` runs reactingParcelFoam
on the parcelInBox tutorial (one 100 um water droplet at 350 K in air at
473 K, one-way, 0.5 s): the droplet matches OpenFOAM exactly in the first
step and to 1e-8 over the first three steps; at 0.5 s (94% of the droplet
evaporated) its temperature agrees to 2e-9, its diameter and the
phase-change mass to 2e-6, the carrier fields to 1e-13. The remaining
difference is the carrier's velocity: the closed box's p_rgh equation has
no reference level, so the velocity is round-off noise (1e-10 m/s) that
differs between the codes, and the droplet's Nusselt number sees it
through sqrt(Re). A restart from OpenFOAM's 0.2 s output matches as well,
and a 0.1% change of the injection temperature must fail the comparison.
The same case two-way coupled, with explicit and with semi-implicit
sources and the linear solvers converged to 1e-14 (the evaporating droplet
now drives a real flow of 1e-6 m/s), matches at 0.5 s to 1e-8 for the
droplet, 4e-11 for the carrier fields and 1e-7 for the written cloud
sources; the VelaCFD run made one-way must fail that comparison.

`tests/lagrangian/spray_validation.sh <build-dir>` runs sprayFoam on the
aachenBomb tutorial (n-heptane injected at 320 K into air at 800 K and
5 MPa; cone nozzle, evaporation with the Bird correction, ReitzDiwakar
breakup, `cellValueSourceCorrection on`) on a coarsened 11x11x25 mesh with
chemistry off and the linear solvers converged to 1e-14. Over 1 ms (about
19,000 parcels injected) every parcel, matched by `origId`, agrees with
OpenFOAM to 1e-12, the carrier fields and the cloud sources to 1e-13 and
the per-step cloud summary to 2e-10; the gate allows 1e-8 and 1e-9. The
same with breakup, the Bird correction and the source correction off
(0.5 ms) and a restart from OpenFOAM's 0.5 ms output match as closely,
and a 0.1% change of the injection temperature must fail the comparison.
With the tutorial's chemistry on (PaSR, seulex ODE), the first 0.5 ms
(before ignition) agree to ~1e-9 for the carrier and the parcels; through
ignition (~0.6 ms) to 2 ms the runs are compared by the maximum and mean
temperature and the CO2 mass (they agree to ~1e-4; the gate allows 5e-4,
and PaSR with `Cmix 0.5` instead of 1, which moves them by 1e-3 to 6e-3,
must fail). Parcel by parcel the runs part at ignition: a parcel that
reaches the critical temperature is evaporated whole at its next
sub-step, and whether a step ends with one more sub-step of ~1e-21 s
(the step fraction ends at 1 - 1e-16 instead of 1, set by round-off of
the parcel's velocity) decides the step in which it vanishes.

`tests/lagrangian/dpm_validation.sh <build-dir>` runs DPMFoam on the
Goldschmidt tutorial (24750 glass beads fluidised by air: coupled cloud,
ErgunWenYu drag, collisions, local rebound on every patch, symmetry front
and back). The linear solvers are tightened in both codes (tolerance
1e-14, PCG for `p`): VelaCFD's DIC and Gauss-Seidel are multicolour
variants that converge along another path than OpenFOAM's sequential ones,
so with loose tolerances the codes would differ by the solver tolerance.
Then:

- the cloud summary of every step agrees to about 1e-11 for 100 steps
  (0.002 s); every parcel and the carrier fields `U.air`, `p`, `alpha.air`
  and `phi.air` at 0.001 s to 1e-9;
- OpenFOAM and VelaCFD both continue VelaCFD's 0.001 s output and agree to
  about 1e-14 (a restart is not the continuous run: `ddt(alpha.air)` is
  zero in its first step, in both codes);
- the bed is chaotic (OpenFOAM's own runs with the particle density changed
  by 1e-9 differ by 1e-5 in single parcel velocities at 0.01 s), so from
  0.01 to 0.05 s the cloud statistics (heights along z) must stay within
  three times OpenFOAM's scatter plus a tenth of the default floor. A
  must-fail control (air viscosity raised by 20%) falls outside these bands
  at every time.

`tests/lagrangian/mppic_validation.sh <build-dir>` runs MPPICFoam on two
tutorials and one variant, with the same tightened solvers:

- Goldschmidt (explicit packing, stochastic isotropy, dual averaging,
  `PlessisMasliyahDrag`): the cloud summary of every step agrees to about
  1e-13 for 6 steps, every parcel at 0.0012 s to 1e-8 and the carrier
  fields to 1e-9. The MPPIC corrections are discontinuous (the packing
  model acts only where a parcel moves up the volume-fraction gradient;
  the limiter and the random draws switch), so a round-off difference
  eventually flips one of them: OpenFOAM's own runs with the particle
  density changed by 1e-9 already differ by 1e-4 in single parcel
  velocities after 6 steps. A restart of both codes from VelaCFD's
  0.0006 s output agrees to about 1e-15. From 0.05 to 0.25 s the cloud
  statistics stay within OpenFOAM's scatter, and the must-fail control
  (air viscosity raised by 20%) falls outside the bands at every time;
- column (implicit packing with gravity and limiting, stochastic
  isotropy): exact for 1250 steps (every parcel at 0.25 s to about 1e-13,
  the carrier fields to 1e-9), and a restart of both codes from VelaCFD's
  0.125 s output;
- the column with two `patchInjection` models added on its top patch (one
  with `normal` sizes starting at 0.001 s, one with fixed sizes),
  `cellValueSourceCorrection on` and a `kEqn` LES carrier (`k.air`,
  `nut.air`, wall functions on the top and bottom walls): about 7000 parcels injected by 0.25 s,
  exact for 1250 steps (summary, parcel counts and the mass of each
  injector to about 1e-12, every parcel at 0.25 s to about 1e-12, the
  carrier fields to 1e-12), and on restart from VelaCFD's 0.125 s output.
  The injectors' modest particle counts keep the packing equation
  solvable: with ten times more mass the cloud packs past `alphaPacked`
  near the top, the volume-fraction equation stops converging in both
  codes (1000 iterations) and the two unconverged solutions part.
