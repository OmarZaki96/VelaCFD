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
| `vela` | `icoUncoupledKinematicParcelDyMFoam`, `uncoupledKinematicParcelDyMFoam` | done: the two passive-cloud solvers on a moving mesh (solid-body and Laplacian motion of a `dynamicMeshDict`): parcels tracked through tets moving from the old to the new points (OpenFOAM's cubic `trackToMovingTri`), rebounding from moving walls, crossing (untransformed) cyclicAMI patches, pair collisions with move-collide sub-cycles; validated on a rotating hopper and on the mixerVesselAMI2D tutorial (with collisions) |
| `vela` | `uncoupledKinematicParcelFoam` | done: a kinematic cloud in a given compressible flow (`hePsiThermo`), with `stochasticDispersionRAS` or `gradientDispersionRAS` from the kEpsilon-family or kOmegaSST fields; validated on the hopper tutorial with a compressible carrier |
| `velaDPM`, `vela` | `DPMFoam` | done (laminar, RAS or LES continuous phase); validated on the Goldschmidt tutorial |
| `vela` | `DPMDyMFoam` | done (laminar continuous phase): DPMFoam on a moving mesh (`dynamicMeshDict`), with the face velocity `Ucf`, CorrectPhi and the mesh-relative flux; validated on the Goldschmidt bed translating (with and without pair collisions) and rotating |
| `vela` | `MPPICDyMFoam` | done (laminar): MPPICFoam on a moving mesh with averaging and isotropy models; packing and damping models are refused on moving meshes, as in OpenFOAM v1912; validated on the MPPICFoam Goldschmidt tutorial translating |
| `velaMPPIC`, `vela` | `MPPICFoam` | done (laminar, RAS or LES continuous phase); validated on the Goldschmidt and column tutorials and the column with patch injectors and a kEqn LES carrier |
| `vela` | `reactingParcelFoam` | in progress: one- or two-way coupled reacting multiphase cloud with heat transfer and evaporation (liquids H2O, C7H16), kinematic surface films; validated on the parcelInBox, filter, rivuletPanel, splashPanel and hotBoxes tutorials; local time stepping (counterFlowFlame2DLTS) |
| `vela` | `reactingHeterogenousParcelFoam` | reactingParcelFoam with a heterogeneous reacting cloud: solid parcels reacting with the carrier's O2 (`MUCSheterogeneousRate`, e.g. magnetite to hematite); validated on the rectangularDuct tutorial |
| `vela` | `simpleReactingParcelFoam` | steady compressible reacting carrier (SIMPLE, RAS) with a steady two-way coupled reacting cloud (`calcFrequency`, `maxTrackTime`, relaxed sources), `stochasticDispersionRAS` and `general` size distributions; validated on the verticalChannel tutorial's physics |
| `vela` | `simpleSprayFoam` | simpleReactingParcelFoam with a steady spray cloud (`sprayCloud1`: patch or manual injection, evaporation, ReitzDiwakar breakup); validated on the verticalChannel tutorial's physics (v1912 has no tutorial for it) |
| `vela` | `sprayFoam` | two-way coupled spray (cone nozzle injection, evaporation, Bird correction, ReitzDiwakar breakup) with chemistry and PaSR combustion; validated on the aachenBomb tutorial |
| `vela` | `sprayDyMFoam` | done: sprayFoam on a moving mesh (`dynamicMeshDict`; no mesh refinement), with `rhoUf`, CorrectPhi and the mesh-relative flux; validated on the reduced aachenBomb with a compressing piston (velocityComponentLaplacian), a translation, a restart, correctPhi off and decomposed (`-parallel`) |
| `vela` | `engineFoam` | done: sprayFoam on a layered engine mesh (`engineGeometry`, crank-angle time): the piston motion, injection times in crank-angle degrees, sprayDyMFoam's pressure equation and the `logSummary` engine summary; validated on the kivaTest engine with aachenBomb's spray, a restart and decomposed (`-parallel`; each processor writes its own `logSummary`, as v1912) |
| `vela` | `coalChemistryFoam` | transonic compressible reacting carrier (PIMPLE, RAS, PaSR) with two clouds: coal (devolatilisation, char burnout, parcel radiation) and limestone (thermo-only), P1 radiation with cloud absorption and emission; validated on the simplifiedSiwek tutorial |
| `vela` | `simpleCoalParcelFoam` | steady compressible reacting carrier (SIMPLE, RAS) with a steady coal cloud (devolatilisation, char burnout, parcel radiation in P1); validated on a channel with the simplifiedSiwek coal physics (v1912 has no tutorial) |
| `vela` | `MPPICInterFoam` | two immiscible incompressible fluids (VOF, as interFoam) carrying an MPPIC cloud, two-way coupled, with the interface force; laminar, kEpsilon or kOmegaSST mixture; validated on the twoPhasePachuka tutorial's physics |

```bash
vela -case hopperInitialState              # application icoUncoupledKinematicParcelFoam
velaIcoUncoupledKinematicParcel -case c -cloud myCloud
vela -case rotatingHopper                  # application icoUncoupledKinematicParcelDyMFoam
vela -case hopperAir                       # application uncoupledKinematicParcelFoam
vela -case Goldschmidt                     # application DPMFoam
vela -case column                          # application MPPICFoam
vela -case parcelInBox                     # application reactingParcelFoam
vela -case rectangularDuct                 # application reactingHeterogenousParcelFoam
vela -case aachenBomb                      # application sprayFoam
vela -case verticalChannel                 # application simpleReactingParcelFoam
vela -case simplifiedSiwek                 # application coalChemistryFoam
vela -case twoPhasePachuka                 # application MPPICInterFoam
vela -case coalChannel                     # application simpleCoalParcelFoam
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
  carrier volume fraction `alphac` of DPMFoam), `TomiyamaDrag` (v2412,
  kinematic clouds), `nonSphereDrag` (`phi`), and `gravity`;
  `pressureGradient`, `virtualMass` (`Cvm`) and `SaffmanMeiLiftForce`, which
  read the carrier velocity `U`. The pressure gradient is the carrier's
  acceleration `ddt(U) + U & grad(U)`; with Euler its time part is zero,
  because OpenFOAM moves the parcels before it solves for `U`. Refused with
  them: moving meshes, `backward` and `CrankNicolson` `ddt(U)` (not for the
  lift), and `cellPoint` interpolation on meshes with wedge patches;
- `injectionModels`: any number of `manualInjection` (a positions file)
  and `patchInjection` (random points on a patch: `parcelsPerSecond`,
  `duration`, a `constant` `flowRateProfile`, patches of triangles and
  quadrilaterals; v2412's `velocityType` `fixedValue` (`U0`), `patchValue`
  (the carrier's value on the injection face) or `zeroGradient` (its value
  in the face's cell); in a v2412 case the random point on a face triangle
  draws its two numbers in v2412's order) models, with `fixedValue` or `normal` sizes and
  `parcelBasisType fixed`, `number` or `mass`. The models run in
  dictionary order and draw from the cloud's random numbers (OpenFOAM's
  generator, seed 0, on the host, in OpenFOAM's order). Parcels are placed
  with `particle::locate` from their cell centre and move over their share
  of the injection step first, each with its own time, as in OpenFOAM;
  transient clouds also take `kinematicLookupTableInjection`,
  `thermoLookupTableInjection`, `reactingLookupTableInjection` and
  `reactingMultiphaseLookupTableInjection` (the injectors of the
  `inputFile` in `constant/`, `parcelsPerSecond` per injector over
  `duration`, `randomise`; as in OpenFOAM v1912 a randomised parcel takes
  its position from a random injector and its properties from injector
  `parcelI*nInjectors/nParcels`);
- `solution cellValueSourceCorrection on` (coupled clouds): the carrier
  velocity a parcel sees includes the momentum the parcels before it gave
  its cell this step. That makes the parcels' moves depend on each other
  in order, so with it on VelaCFD moves them one after the other on one
  host core (exact, but not parallel). Stochastic dispersion, breakup
  that draws random numbers, `splashBai` and steady coupled clouds move
  the same way. On GPU builds such a move works on host copies of the
  arrays it uses. By default each array is copied in full, both ways.
  With `VELA_HOST_SCOPE_LAZY=1` (Linux, opt-in for now), large arrays are
  copied in 64 KB blocks when first touched, and only written blocks go
  back. A move of a few parcels on a large mesh then copies a few
  megabytes instead of every carrier field, with identical results.
  Arrays a move reads almost whole get full copies for the next 16
  moves.
  `VELA_PARALLEL_CELL_VALUE_CORRECTION=1` (opt-in, off by default) moves
  a cloud with `cellValueSourceCorrection` in parallel instead. Each parcel then sees the sources
  already in its cell when the move starts, plus k/N of the cell's
  sources of the last step, where k is its rank among the N parcels that
  start the move in that cell (in parcel order), as an estimate of what
  the parcels before it would have added. This is not OpenFOAM's result
  and a notice says so. It is repeatable and the same on any thread
  count. On the aachenBomb spray gate (11x11x25 mesh, 1 ms, 5 to 80
  million parcels per second) cloud mass, momentum and penetration end
  within 0.1 to 2.4% of the in-order run, kinetic energy within 1 to 5%;
- `patchInteractionModel`: `standardWallInteraction` (`rebound` with `e`
  and `mu`, `stick`, `escape`, `none`), `localInteraction` (the same per
  patch, patches matched by name or regular expression; `e` and `mu`
  default to 1 and 0) or `none`, with `writeToFile yes` writing the
  per-step fate table
  `postProcessing/lagrangian/<cloud>/patchInteractionModel/<start>/<model>.dat`
  (transient clouds: OpenFOAM v1912 stops at a steady cloud's second
  evolve with it, so VelaCFD reports it as ignored there); parcels
  reaching a non-wall patch without a rule leave the domain, as in
  OpenFOAM (and are counted as escaped by the system even when a local
  rule rebounds them, as OpenFOAM does);
- OpenFOAM v2412's `multiInteraction` with a `standardWallInteraction`
  and a `recycleInteraction` sub-model (in either order;
  `oneInteractionOnly` is read). `recycleInteraction` removes a parcel at
  each outlet of `recyclePatches ((outlet inlet) ...)` and, after the
  step's report, puts it back at a random point of the inlet patch
  (drawn as v2412's patch injection does) with `nParticle` times
  `recycleFraction` and the carrier velocity of its cell. The log reports
  each sub-model as v2412 does (removed and injected parcels and mass per
  patch), and the counters are kept in the cloud's OutputProperties for
  restarts. Not supported yet: steady or decomposed clouds, pair
  collisions or MPPIC, `outputByInjectorId`, outlets that are walls, and
  other sub-models;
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
  can continue the other's run. With `writeFormat binary` the parcel files
  are binary as in OpenFOAM (collision records as compact offset-and-value
  lists, `<type>FieldCompactField`; in ASCII as lists of lists), and
  binary clouds are read back. With `pairCollision` the
  `uniform/lagrangian/referredParticleCloud/cloudProperties` of v1912's
  referred-parcel cloud is written too.

cellPoint interpolation of a vector carrier field applies volPointInterpolation's
point constraints: on symmetry and symmetryPlane patches a point value is
replaced by the mean of itself and its mirror image, and the points on the
edges between those and other patches take the combined constraint.

A parcel that reaches a symmetry or symmetryPlane patch is reflected
(`U = (I - 2 n n) & U` with the face's normal, as OpenFOAM's
`hitSymmetryPatch`) and tracks on; colliding parcels are not (refused).

Refused by name (`unsupported [...]`): steady clouds,
other forces, injection models, size distributions and interaction models,
the `particleTrap` cloud function and `particleCollector` with
`removeCollected` (they change the parcels), other collision models, clouds that reach
wedge patches or cyclic types other than `cyclic` and `cyclicAMI`, cellPoint interpolation of `U` on meshes
with wedge patches and the pre-v1706 `positions`-only cloud format.
Every cloud solver (reacting, spray, coal, kinematic, MPPIC and the
VoF and buoyant clouds as well as the passive ones) takes parcels across
`cyclic` and `cyclicAMI` patches, and turns their velocity on a rotational
cyclic, also where a decomposition splits the cyclic into a
`processorCyclic`.

Decomposed runs (`-parallel`) follow v1912's parallel clouds: a parcel that
reaches a processor boundary finishes its step on the neighbouring
processor (parcels pass on in ascending neighbour order until none is left
moving), each processor draws from its own random numbers (seeded with
its processor number), and the draws OpenFOAM makes on the master (cone
directions, patch injection areas, the injection-count draw) are shared.
A parcel injected at a point belongs to the highest-numbered processor
that finds its cell. `cellPoint` interpolation adds the contributions of
every processor to the points they share. With cyclic patches it then adds
each point's cyclic images, whether the cyclic stays on one processor or
is split between two (`processorCyclic`, every patch point), and from
v2012 scales the boundary points by the inverse of the interpolation of
one, as `volPointInterpolation` does (`syncUntransformedData`,
`addSeparated`, the normalisation, `pushUntransformedData`). On rotational
cyclics the images of vectors are turned by the cyclic's transform; a
`processorCyclic` patch takes it, as `processorCyclicPolyPatch` does, from
its refer patch's rotation axis and centre and the face furthest from the
axis on each side of the split. A processorCyclic that rotates without the
`rotational` transform keyword is refused. The cloud summary and the
spray penetration are those of the whole cloud. `facePostProcessing`
surfaces are merged on the master as v1912 does: the points processors
share become one, kept by the lowest-numbered processor, and the faces
and their values follow in processor order. Pair collisions and MPPIC
clouds run decomposed too (see their sections), also when a translational
cyclic is split between processors (`processorCyclic`). The gate cases `aachenBombSpray` (sprayFoam), `mppicColumn`
(MPPICFoam column), `dpmCollide` (DPMFoam, parcels in contact across
the processor boundary and with the walls next to it) and `coalSiwek`
(coalChemistryFoam) in `tests/parallel/parallel_validation.sh` compare
decomposed runs parcel by parcel with OpenFOAM's on every processor.
coalChemistryFoam's `cellSet` fvOptions read each processor's own sets,
and its P1 radiation takes v1912's processor-face gammaRad: the clouds'
absorption has zero values on processor patches, so the face value there
is not the neighbour cell's. The cloud summaries (temperature range,
transferred masses, particles per parcel) are those of all processors.
Steady clouds (simpleReactingParcelFoam, simpleSprayFoam,
simpleCoalParcelFoam) run decomposed as well: the steady injection's
parcel count and the spray's average parcel mass come from the master's
draw, the restored cloud's generator is reseeded with the processor
number (v1912 `Random(rnd, true)`), and when a cloud function's per-parcel
hit slots overflow every processor starts the evolve again together. The
`parallel`, `parallelSpray` (simple_reacting_validation.sh) and `parallel`
(simple_coal_validation.sh) cases compare them with OpenFOAM `-parallel`,
the channel split across its central inlet.
OpenFOAM 13 clouds (the `clouds` fvModel) run decomposed as OpenFOAM 13
does: each processor's generators are seeded with
(UINT64_MAX/nProcs)*myProcNo added, the patch area fraction and the disc
positions of `coneInjection` are drawn on the master, the positions and
sizes on the processor that injects, each processor counts its own particle
ids, and the parcels' mass is summed over the processors for the particle
numbers. The cases `patchPar` (2 processors, the inlet patch split) and
`sprayPar` (4 processors, parcels crossing processor boundaries) of
`tests/lagrangian/foundation_clouds_validation.sh` compare them with stored
OpenFOAM 13 `-parallel` results.

`patchPostProcessing` cloud functions write, at each write time,
`postProcessing/lagrangian/<cloud>/<name>/<time>/<patch>.post` for each of
their `patches` (names or quoted regular expressions): the state of the
first `maxStoredParcels` parcels that reached the patch since the last
write, sampled on the face before the patch interaction, one line each
(time, processor, then every property of OpenFOAM's `writeProperties`, or
those matching `fields`), under a header naming them, as OpenFOAM v1912
(steady clouds: the samples of the write iteration's evolve only). Kinematic,
thermo and reacting (single or multiphase) clouds, and colliding clouds
without a collision model; colliding clouds with collisions, MPPIC and
heterogeneous clouds and sprays with child parcels refuse them for now.
OpenFOAM v2412's `particlePostProcessing` (its `patches` form) writes the
same samples, with the parcel's `UCorrect`, as v2412 does:
`<patch>.dat`, a `# Time` header padded to the write precision followed by
the property names as a quoted string, and each line's time in scientific
notation, a tab, then the record.

The v2412 `ReynoldsNumber` and `WeberNumber` cloud functions (`sigma`) of
kinematic clouds write the `Re` and `We` parcel fields at write times. As in
v2412, every parcel's number uses the carrier density, velocity and
viscosity left in the evolve's tracking data, which are those of the last
parcel moved, not its own (with collisions: the last parcel moved in the
last move-collide sub-cycle's linear track). Thermo, reacting, spray and
MPPIC clouds refuse them for now. Thermo, reacting and spray clouds use
v2412's thermo forms: `ReynoldsNumber` with the parcel's surface values
(the trackingData's temperature, density and heat capacity, the viscosity
and conductivity in the parcel's cell), `NusseltNumber` (RanzMarshall) and
`HeatTransferCoeff` (`Nu kappas/d`), and, in reacting and spray clouds,
`WeberNumber` with the carrier interpolated at the parcel and the liquids'
surface tension (`tests/lagrangian/spray_numbers_v2412_validation.sh`).
Multiphase and heterogeneous clouds refuse them.

The v2412 `patchInteractionFields` cloud function writes
`<cloud>:<name>:mass` and `<cloud>:<name>:count`, the parcels' mass
(`nParticle` times the parcel mass) and number hitting each boundary face,
at write times. As in v2412, `resetMode` zeroes only the internal field, so
the hits accumulate in every mode. `particleHistogram` (on `patches`; its
`faceZones` form is refused) bins the diameters of the first
`maxStoredParcels` parcels hitting each patch between writes into `nBins`
bins of [`min`, `max`], weighted by `nParticle`, with a running total, in
`postProcessing/lagrangian/<cloud>/<name>/<time>/<patch>.dat`.
`particleZoneInfo` (`writer vtk`) records every parcel that moves in its
`cellZone`: as in v2412, the first sub-step there sets `time0` (the time
value plus the sub-step), `d0` and `mass0`, and every later one adds its
time to `age` and replaces the position, `d` and `mass`. At write times it
writes `particles.dat` and `zoneParticles.vtp` in
`postProcessing/lagrangian/<cloud>/<name>/<time>/` and keeps the list in
the cloud's OutputProperties, from which a restart continues. Steady
clouds, decomposed runs, other writers and `formatOptions` are refused. `tests/lagrangian/cloud_functions_v2412_validation.sh`
compares both, and `particlePostProcessing`, with stored v2412 results.

In decomposed runs the cloud functions behave as OpenFOAM v1912's: the
master gathers the processors' `patchPostProcessing` samples (processor
order, then sorted by time) and writes the `.post` files under its own
header; `particleCollector` and `facePostProcessing` totals are summed
over the processors and only the master writes the `.dat` files and
collector surfaces (each processor stores the sums of its processor
subtree in its `OutputProperties`, as `gatherList` leaves them); the
field-writing functions write each processor's fields; `particleTracks`
counts face crossings per processor by (origProc, origId) and writes each
processor's samples in its own directory. `facePostProcessing` surfaces
(`surfaceFormat` other than `none`) are refused in decomposed runs for
now. The `parallel` case of
`tests/lagrangian/uncoupled_kinematic_validation.sh` checks all of these
against OpenFOAM `-parallel`.

`particleTracks` cloud functions sample each parcel at every
`trackInterval`-th face it crosses (at most `maxSamples` samples per parcel,
counted over the run) and write the samples at each write time as the
cloud `<time>/lagrangian/<cloud>Tracks` with the owner cloud's fields, plus
`uniform/lagrangian/<cloud>Tracks/cloudProperties`; `resetOnWrite` clears
them after each write, as OpenFOAM v1912. Kinematic, thermo and reacting
multiphase clouds; a steady cloud samples only in the evolves at write
times and writes that evolve's samples. Colliding, MPPIC and spray clouds
report the function as ignored for now.

`facePostProcessing` cloud functions sum the mass of the parcels crossing
each face of their `faceZones` (cyclic baffles counted on the face a
parcel leaves by) and write at each write time the zone totals (log and
`postProcessing/lagrangian/<cloud>/<name>/<start>/facePostProcessing_<zone>.dat`
with `log yes`) and, with `surfaceFormat vtk`, the per-face total mass and
mean mass flow rate as `<time>/<zone>.vtp`, as OpenFOAM v1912 (transient
clouds; colliding and MPPIC clouds report them as ignored, and so do steady
clouds: OpenFOAM v1912 crashes writing them after the first evolve).

`voidFraction` writes the cloud's volume fraction `<cloud>Theta` (the
sum over each parcel's tracking sub-steps of dt*nParticle*volume in its
cell, divided by deltaT*V) at each write time; steady clouds too. MPPIC
clouds and sprays that make child parcels report it as ignored.

`particleErosion` (Finnie's model: `p`, `psi` and `K`, default 2) adds each
parcel impact on its `patches` to the boundary values of `<cloud>Q`, and
`patchCollisionDensity` counts the hits of every patch per face area
(`minSpeed`, default -1, on the normal impact speed), writing
`<cloud>:collisionDensity` and its rate since the previous write. Both
accumulate over the run and continue from the start time's files on a
restart, as OpenFOAM v1912. A steady cloud writes at each write time only
that evolve's hits (OpenFOAM restores the functions after each evolve: the
erosion field restarts from zero after the first evolve, the collision
density from the start time's values). Colliding, MPPIC, heterogeneous and
child-making spray clouds report them as ignored.

`particleCollector` sums the mass (nParticle*mass, negated for parcels
moving against the normal with `negateParcelsOppositeNormal`) of the
parcels whose tracking sub-steps cross its polygons (`polygon`,
`polygonWithNormal`) or concentric circle sectors (`concentricCircle`; one
sector: four quadrants about a reference direction drawn from the cloud's
random numbers), optionally for one `parcelType`. At each write time it
writes the totals and mean mass flow rates to the log,
`postProcessing/lagrangian/<cloud>/<name>/<start>/particleCollector.dat`
(`log yes`) and `<time>/collector.vtp` (`surfaceFormat vtk`), and keeps
them in the cloud's output properties (rounded to writePrecision as
OpenFOAM's dictionary does), from which a restart continues. A steady
cloud adds at each write time that evolve's mass to the stored totals,
with the mean flow rate taken over the time since 0 (OpenFOAM v1912's
restored copies; the first evolve after the start uses the start time) and
no `.dat` lines after the first evolve. `removeCollected yes` is refused,
and colliding, MPPIC, heterogeneous and child-making spray clouds report it
as ignored.

Steady clouds track each parcel over the whole `maxTrackTime`, so a parcel
can hit walls or cross collector planes many times in one evolve: when the
per-parcel buffers of these functions overflow, VelaCFD repeats the evolve
from the stored state with larger buffers.

## uncoupledKinematicParcelFoam cases

As icoUncoupledKinematicParcelFoam, with a compressible carrier read once
and frozen: `U`, and a `psiThermo` (`hePsiThermo`, `pureMixture`) built
from `p` and `T`, which gives `rho = psi p` and the viscosity `thermo:mu`
(so `interpolationSchemes` names `thermo:mu`, not `mu`). The cloud is a
plain kinematic cloud: there is no collision model (`collisionModel` is
not read) and the summary has no rotational energy. The turbulence model
is constructed but never solved; `stochasticDispersionRAS` and
`gradientDispersionRAS` take `k` and
`epsilon` as read (kEpsilon family) or `epsilon = betaStar k omega`
(kOmegaSST). `rho`, `p`, `T`, the mass flux `phi` (`linearInterpolate(rho
U) & Sf`) and the turbulence fields are written unchanged, as OpenFOAM
does. Not supported: `rhoThermo`, multi-component mixtures and other
dispersion models. Decomposed runs (`-parallel`) are supported, cloud
functions included (see below).

## reactingHeterogenousParcelFoam cases

reactingParcelFoam's carrier with a `ReactingHeterogeneousCloud`: pure
solid parcels (`singleMixtureFraction` with `YSolidTot0 1`; no
thermophysical liquids) whose solids react with the carrier's O2. The
reaction model is `MUCSheterogeneousRate` (`nuFuel fuel + nuOx O2 ->
nuProd product`, a shrinking unreacted core with film diffusion
`D12`, product-layer diffusion `D12 epsilon/gamma` and the surface rate
`A exp(-Ea/(R T))`), or `none`. Each parcel carries `nF` progress
variables `F` (only the fuel's is used); the reaction heat `Hf(product) -
Hf(fuel)` goes to the parcel (fraction `hRetentionCoeff (1 - (T/TMax)^2)`)
or the carrier, and the O2 taken leaves the carrier with its enthalpy.
Parcels keep their volume (`constantVolume true`) or their density. The
solids come from `thermophysicalProperties` `solids`, with
`defaultCoeffs no` and a `<name>Coeffs` dictionary (`rho`, `Cp`, `kappa`,
`Hf`, `emissivity`, `W`) or `defaultCoeffs yes` (C, ash, CaCO3).

v1912 details reproduced: the `O2` coefficient is not read (the carrier
specie must be named O2); each `F<i>` file holds the last parcel's value
for every parcel; a restart reads `F0` only and every parcel burns again
(`canCombust 1`); the reaction mass is written as
`heterogeneousReactionModel { mass ...; }`. Decomposed runs (`-parallel`)
are supported; each processor's `F<i>` files hold its own last parcel's
value, as v1912's. Not supported: other heterogeneous models and surface
films.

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

In decomposed runs a parcel also collides with the parcels and wall faces
of other processors, as v1912's `InteractionLists` refers them: a cell
(wall face) whose box overlaps another processor's box, extended by
`maxInteractionDistance`, is offered to it once at start-up and kept if it
reaches one of its cells. In every move-collide sub-cycle the parcels of
the kept cells are sent over (by cell, in parcel order) with the wall
velocity of the kept faces; a referred parcel is located in the first tet
of the first nearby cell as v1912 does (its position goes through that
tet's barycentric coordinates), and its contacts with real parcels follow
their real-real contacts. Collision records hold the other parcel's
`origProc` and `origId`. The number of move-collide sub-cycles is the
largest any processor needs (v1912 reduces the pair and wall models'
counts with max). The cells near each cell are listed in the order v1912's
octree search returns them (a hash table sized for a hundredth of the
cells), so parcels meet their partners, and the collision records come out,
in v1912's order on every processor.

Across translational cyclic patches (also split between processors)
parcels and wall faces are referred through the cyclics' separations, as
OpenFOAM's `InteractionLists` does with `globalIndexAndTransform`: every
processor's box, moved by each sign combination of the separations, takes
the cells and wall faces in range, also on the same processor in a serial
run, and the referred parcels are moved back by the separation. The gate
`tests/lagrangian/cyclic_crossing_v2412_validation.sh` (case `collide`)
checks collisions across two periodic directions against OpenFOAM v2412,
serial, restarted and split both ways.

Refused: other pair and wall models, cohesion between parcels, a `U`
field name other than the solver's carrier velocity (`U`, or `U.air` in
DPMFoam), rotational cyclic, cyclicAMI and cyclicSlip patches, more than
three independent cyclic separations, cyclic patches on moving meshes and
moving meshes in decomposed runs.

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

Refused: time schemes other than Euler, `adjustTimeStep` and coupled
(cyclic) patches; MRF zones and `fvOptions` are ignored with a notice
(DPMFoam has none). Decomposed runs (`-parallel`) are supported.

## MPPICFoam cases

MPPICFoam is DPMFoam with an MPPIC cloud (`basicKinematicMPPICCloud`): no
collision model; instead, after the parcels have moved, the cloud's
sub-models correct their velocities from averages of the parcels around
them, as OpenFOAM v1912's `MPPICCloud::motion` does:

- `averagingMethod` (in `solution`): `basic` (cell values) or `dual` (cell
  and point values, each parcel weighted by its barycentric coordinates);
  OpenFOAM v2106 and later default it to `basic`, v2006 and earlier and
  OpenFOAM 13/14 require it.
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

Decomposed runs (`-parallel`) follow v1912: `dual` averages sum the point
values of the processors sharing a point (point volumes once, every
average when it is divided by its weight; the radius, a copy of the
already summed volume average, is summed again and the collision
frequency's weight is not, as in v1912); the implicit packing model's
equation and flux see the processor faces (the mean-flux limiting
leaves them alone), and a parcel that changes processor during a
corrector move continues it with `(1 - stepFraction) UCorrect`. The
stochastic isotropy model draws from each processor's own random numbers,
so a decomposed run differs from a serial one exactly as OpenFOAM's does.

On meshes with translational cyclic patches the `dual` point values are
summed over the cyclic copies of each point first (the points matched
face by face across every cyclic pair, so an edge of a box periodic in
two directions joins its four copies), as `globalMeshData::syncPointData`
does, then over processors, the processorCyclic copies included.
On rotational cyclics the vector averages of a point's copies are turned
into each copy's frame (`syncPointData` with `mapDistribute::transform`);
rotational cyclics split between processors (`processorCyclic`) are
refused with `dual` averaging. Note that a
decomposed MPPIC run drifts from its serial one within a few steps in
OpenFOAM too (the relaxation damping amplifies round-off in the velocity
variance of parcels injected with one velocity), so the gate compares a
split run with OpenFOAM's run split the same way, and a run split across
a periodic direction (where OpenFOAM v2412's own split run differs from
its serial one from the first step) with the serial run after two steps.

Parcels write `UCorrect` and read it back on restart. Refused: the
`Lun` and `exponential` particle stress models, the explicit packing model
with `basic` averaging and steady clouds.

The MPPICFoam `injectionChannel` tutorial cannot serve as a reference: in
OpenFOAM v1912 its carrier diverges within three steps even with no
parcels and any time step. Patch injection is validated instead on the
column tutorial with two `patchInjection` models added (below).

## MPPICInterFoam cases

MPPICInterFoam is interFoam with an MPPIC cloud (the MPPICFoam cloud
above) in the mixture. After the cloud has moved, the carrier volume
fraction `alphac = max(1 - theta, 1 - alphaMax)` enters the VOF equations
as in OpenFOAM v1912:

- the phase fraction is transported with the carrier flux
  `alphaPhic = interpolate(alphac) phi` (also in the compression flux), and
  MULES sees `alphac` as the density (its implicit predictor gains
  `-Sp(ddt(alphac) + div(alphaPhic), alpha)`);
- the momentum equation is `ddt(alphac rho, U) - Sp(ddt(rho) +
  div(rhoPhi), U) + div(rhoPhi, U)` plus the stress of the phase model
  (`alpha = alphac`, `rho` the mixture density) and the cloud's momentum
  source, whose explicit part, with surface tension and gravity, goes into
  the face forces of the p_rgh equation
  `laplacian(alphac_f rAUc_f, p_rgh) == ddt(alphac) + div(alphac_f phiHbyA)`;
- the parcels feel the interface through the `interface` particle force
  `C m grad(alpha (1 - alpha))` (interpolated `cell` or `cellPoint` as
  `gradAlpha` in the cloud's `interpolationSchemes`), the mixture density
  and viscosity, and `alphac` in the dense drag models.

Two OpenFOAM v1912 details are reproduced because they change the
numbers: reading `alphac`'s old level refreshes it once per time index,
and the alpha sub-cycles run at their own time indices, so with
`nAlphaSubCycles > 1` the `ddt(alphac)` terms are zero except in the first
sub-cycle of the first step (the time index continues from
`uniform/time` on restart); and `ddt(alphac rho, U)` takes its first old
level from `alphac` as read (zero on a fresh start).

Decomposed runs (`-parallel`) are supported and follow OpenFOAM v1912's
(a processor without parcels still takes part in the stochastic isotropy
model's averages). Refused: local time stepping, time schemes other than
Euler, moving meshes, `fvOptions` and coupled (cyclic, AMI) patches.

The twoPhasePachuka tutorial's curved mesh cannot serve as a reference:
OpenFOAM v1912 diverges on it within two steps. The gate uses the
tutorial's physics on a box of the same size (below).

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

Local time stepping (`ddtSchemes { default localEuler; }`, the
counterFlowFlame2DLTS tutorial) follows v1912's reactingParcelFoam
`setRDeltaT.H`: the flow scale from `maxCo` and `maxDeltaT`, the temperature
scale `|hsTrans/(V deltaT) + Qdot| / (alphaTemp rho Cp T)` (`alphaTemp`
default 0.05), smoothing 0.1 and damping 0.2 by default; the cloud then
tracks as a steady cloud, and an inactive cloud (`solution { active no; }`)
is skipped. Validated in `tests/combustion/reacting_validation.sh`.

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
  `enthalpyTransfer latentHeat` or `enthalpyDifference`; OpenFOAM v2412's
  `liquidEvapFuchsKnudsen` (evaporation and condensation of a `(liquid
  solid)` `solution`: `gamma`, `alpham`, `activityCoefficient Hoff` with
  `ic`; it also runs on a parcel without liquid, and condensation is not
  limited);
- OpenFOAM v2412's `volumeUpdateMethod constantRho`, `constantVolume` or
  `updateRhoAndVol` (the volume changes by each phase's mass change over
  its density; the solid term adds the solid mass change, as v2412 does),
  and no `rho0`: the parcel density is then the composition's
  (`CompositionModel::rho`, the components' densities weighted by their
  mole fractions, solids with `W`) at `T0` and the cell pressure;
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

Cloud radiation, devolatilisation and surface reactions run in
coalChemistryFoam only (below). Not yet: parcels hitting a surface film.

An inactive cloud (`solution { active no; }`) is read no further, as in
OpenFOAM. With `solvePrimaryRegion no` in `PIMPLE` only the cloud and the
surface film are solved; the gas stays as read.

### Surface films

A liquid film on walls (`constant/surfaceFilmProperties`, OpenFOAM v1912's
`regionModels::surfaceFilmModels`) evolves after the cloud in each time
step, on its own region mesh: a single layer of cells made by
`extrudeToRegionMesh` from the wall patches, each cell coupled through a
`mappedWall` patch (`sampleMode nearestPatchFace`) to the primary face it
was extruded from. A film may cover several wall patches (one coupled
patch each, as hotBoxes' boxes and floor; serial runs only). Supported so
far:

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
  and the wall, no radiation; to the gas also
  `mappedConvectiveHeatTransfer`: the gas field `htcConv` (read from the
  start time, written with the gas fields) is `convectiveHeatTransfer` on
  the film patches (`L`; Re = rho |U_cell - U_wall| L/mu, Pr = mu Cp/kappaEff,
  0.664 Re^1/2 Pr^1/3 kappaEff/L below Re 5e5, 0.037 Re^0.8 Pr^1/3
  kappaEff/L above), recomputed at each film step and taken by the film
  cells;
- the gas `T` and `U` on the film patches `mapped` from the film region
  (`field Tsf` and `Usf`, `sampleMode nearestPatchFace`): the film's
  surface temperature and laminar surface velocity sqrt(2) Uf of its last
  step (before the film's first step the coupled faces' `Tf` and `Uf`);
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
- `injectionModels` `curvatureSeparation` (`deltaByR1Min`,
  `definedPatchRadii` by patch name or quoted regular expression) and
  `drippingInjection` (`deltaStable`, `particlesPerParcel`, a
  `RosinRammler`, `uniform` or `fixedValue` `parcelDistribution`), run in
  list order as v1912 does: a later model overwrites the mass an earlier
  one marked in the cells where it ejects nothing (that separated mass is
  lost, not injected), and curvatureSeparation's own injected-mass total
  stays 0;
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
models, other injection models, transfer models, other phase change models, film radiation, other
film turbulence models and forces, `zeroForcePatches`, decomposed runs
(and, with more than one coupled patch, `mappedField` temperatures and
`VoFPatchTransfer`).

Parcels and the film (`subModels surfaceFilmModel thermoSurfaceFilm` in a
reacting or reacting multiphase cloud of reactingParcelFoam, OpenFOAM's
`ThermoSurfaceFilm`): a parcel reaching the film's wall patch is absorbed
(its mass, tangential momentum, impingement pressure and sensible enthalpy
go to the film at its next step), bounces, or with `interactionType
splashBai` (`deltaWet`, `Adry`, `Awet`, `Cf`, `parcelsPerSplash`,
`splashParcelType`) splashes: dry or wet by the film thickness under it,
absorbed, bounced or split into `parcelsPerSplash` new parcels thrown back
into the gas, with OpenFOAM's random sequence (the cloud's moves then run
in one device thread). The cloud writes the absorbed / ejected / splash
counters to its `OutputProperties` and reads them back on restart.
The mass the film's injection models (`curvatureSeparation`,
`drippingInjection`) eject becomes parcels at the start of the cloud's
next step (before the injectors'), one per face of the film's patch, at
1.1 times the larger of the diameter and the film thickness off the wall,
with the film's surface velocity sqrt(2) U, density, temperature and Cp
(`ejectedParcelType`). Not supported yet: the film in spray clouds.

The gate `tests/film/film_cloud_validation.sh` runs the splashPanel
tutorial (drops splashing on a thermo film, 0.1 s, and a restart from
OpenFOAM's 0.05 s output) against OpenFOAM: every step's parcel and splash
counts are the same, and the parcels, the film and the gas agree to ~1e-10.
It also runs the film's injection models on the same panel: dripping from
the film with gravity reversed (0.1 s), and curvature separation alone
(0.028 s; later, cells emptied by separation keep a round-off film whose
temperature follows round-off, in OpenFOAM against itself too).

The gate `tests/film/film_validation.sh` runs the rivuletPanel tutorial
(0.005 s, and a restart from OpenFOAM's 0.0025 s output), kinematic and
with a thermo film entering warmer than the gas, and an evaporating film
with the gas solved (laminar, and kEpsilon with the film wall
functions), against OpenFOAM: the film fields agree to ~1e-7 of
their largest values (the evaporating case and its gas to ~1e-9), the time
steps are the same.

## simpleReactingParcelFoam cases

simpleReactingParcelFoam solves a steady compressible reacting carrier
(`heRhoThermo` with a multi-component mixture, RAS turbulence) with
OpenFOAM v1912's SIMPLE loop: the cloud evolves, then momentum (with
`rho g` and the cloud's momentum source), species and energy (no time
derivatives), the pressure equation with the cloud's mass source (no
reference level, `p` relaxed, `rho` from the thermo clipped to the
`SIMPLE` dictionary's `rhoMin`/`rhoMax` and relaxed) and the turbulence.

The cloud (`reactingCloud1`, the reacting multiphase cloud of
reactingParcelFoam, above) is steady (`transient no`, forced for
`steadyState` ddt schemes):

- it evolves every `calcFrequency` iterations and at write times: it
  injects the whole flow rate once (`massFlowRate`, parcels of volume
  fraction 1/n, no `SOI` needed), tracks every parcel for `maxTrackTime`,
  relaxes the sources towards the previous ones (`sourceTerms schemes`
  coefficients) and then restores the parcels, random numbers and
  sub-model statistics, as OpenFOAM's `storeState`/`restoreState`; the
  written cloud is therefore empty (no `lagrangian` files), and the
  sources of the last evolve are read back on restart
  (`resetOnStartup false`);
- `stochasticDispersionRAS` (turbulent velocity fluctuations from `k` and
  `epsilon`, or `omega` through `betaStar`), `gradientDispersionRAS` (the
  fluctuation along `-grad(k)`, `gradSchemes` `grad(k)`) and the `general`
  size distribution are supported for every reacting cloud.

simpleSprayFoam is the same solver with a spray cloud (`sprayCloud1`,
`constant/sprayCloud1Properties`: sprayFoam's cloud, below, tracked in
steady mode). Steady spray parcels take the liquids' density, Cp, surface
tension and viscosity at the cell pressure and `T0` when injected. As in
v1912, a spray cloud with `patchInjection` draws one random number when
it is built (the injectors' average parcel mass), and every steady evolve
after the first starts from a reseeded generator (the stored copy's
`Random` is reset to its seed).

In OpenFOAM 13 and 14 cases, steady clouds inject with `patchInjection` or
`coneInjection` (the parcels and the mass of one second each iteration; `SOI`
and `duration` are not used). `manualInjection` in a steady cloud is an error
there, as in OpenFOAM.

Not yet: steady tracking with collisions or MPPIC packing,
`coneNozzleInjection` and OpenFOAM v1912's `coneInjection` in a steady
cloud, and the
`verticalChannel` tutorial's own mesh, on which OpenFOAM v1912 itself
diverges at the first iteration (see the validation below).

## coalChemistryFoam cases

coalChemistryFoam solves a compressible reacting carrier (`hePsiThermo`
with a multi-component mixture, RAS turbulence, chemistry and combustion)
with two clouds, as OpenFOAM v1912's coalChemistryFoam: each step computes
`rhoEffLagrangian` and `pDyn`, evolves `coalCloud1` then `limestoneCloud1`,
solves `rhoEqn`, then the PIMPLE correctors (momentum with `rho g` and both
clouds' momentum sources, species with the coal's mass sources, energy
with `rho (U & g)`, the heat release, both clouds' enthalpy sources and
the radiation source, and the pressure equation) and `rho = thermo.rho()`.
The pressure equation is the legacy transonic form (`transonic yes`):
`ddt(psi, p) + div(phid, p) - laplacian(rho rAU, p) == Srho`, with the
coal's mass source; non-transonic cases use sprayFoam's.

Local time stepping (`ddtSchemes { default localEuler; }`) follows v1912's
coalChemistryFoam `setRDeltaT.H`, reactingParcelFoam's with the enthalpy
sources of both clouds; the clouds then track as steady clouds
(`calcFrequency`, `maxTrackTime`, a `massFlowRate` for the injectors).

- `coalCloud1` is a reacting multiphase cloud (gas, liquid and solid
  phases, the solids from `SLGThermo`: `C`, `ash`, `CaCO3` or a
  `solids` dictionary) with `constantRateDevolatilisation` (volatiles
  released at a constant rate above `TDevol`, until each is down to
  `residualCoeff` of its initial mass; `LDevol` latent heat) and
  `COxidationKineticDiffusionLimitedRate` (char burnout `C(s) + Sb O2 ->
  CO2` once devolatilisation is done, with the reaction heat shared by
  `hRetentionCoeff`).
- `limestoneCloud1` is a thermo-only cloud (`basicThermoCloud`: constant
  `Cp0`, heat transfer and radiation, no mass transfer).
- Cloud radiation (`radiation on` in a cloud's `subModels`, `epsilon0`,
  `f0`): parcels absorb `G/4` and emit `sigma T^4` over their projected
  area, and each cloud writes `radAreaP`, `radT4` and `radAreaPT4`. The
  `P1` model takes `binaryAbsorptionEmission` with a `constant` model and
  `cloudAbsorptionEmission` (the clouds' absorption and emission added to
  the gas's in the G equation) and `scatterModel cloudScatter`.
- `fixedTemperatureConstraint` and `limitTemperature` use the cell's
  mixture for multi-component thermo.

simpleCoalParcelFoam is simpleReactingParcelFoam (below) with one coal
cloud (`reactingCloud1`, the coal sub-models and cloud radiation above):
the energy equation sums `rho (U & g)` and the heat release before the
cloud's source, and the pressure equation takes `psi p` out of the
thermo's density before the solution and adds it back after it. A steady
coal cloud also relaxes its radiation sums (`sourceTerms` scheme
`radiation`) and reads them back on restart; transient clouds scale them
with the same coefficient.

Not yet: other devolatilisation and surface reaction models, the
`singleMixtureFraction` composition with several phases of one kind,
soot.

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

- `coneInjection` (OpenFOAM v1912's, in reacting clouds too: `positionAxis`
  points and axes, `parcelsPerInjector`, `flowRateProfile`, `Umag`,
  `thetaInner`/`thetaOuter`; parcel i of a step leaves injector i modulo
  their number at a random angle in the cone), as in hotBoxes;
- `coneNozzleInjection` (`injectionMethod disc` or `point`, `flowType
  constantVelocity` or `flowRateAndDischarge`),
  with a `table` flow rate profile, `RosinRammler` (v1912's `d`, or v2412's
  `lambda` sampled by v2412's formula; or `uniform`, `normal`,
  `fixedValue`) sizes and OpenFOAM's random stream; the liquid density of
  the injected parcels and the parcel count `nParticle` from the injected
  mass, as OpenFOAM. v2412's moving injector: `position` and `direction`
  as `table`s of the time since SOI (point injectors); each parcel is
  placed at the table's position at its injection time and gets the
  injector velocity (position(t) - position(t0))/(t - t0) since the
  previous parcel, a direction table gets new tangents per parcel, and
  `t0` is written to the OutputProperties (movingInjectorBox matches
  v2412);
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
- `breakupModel none`, `ReitzDiwakar` (bag and stripping breakup) or `TAB`
  (Taylor analogy: the distortion `y`, `yDot` solved each step with
  `Comega`, `Cmu` and `WeCrit` from `TABCoeffs`, product sizes drawn from
  the `SMDCalculationMethod` `method1` or `method2` distribution with the
  cloud's random numbers in OpenFOAM's order), `ETAB` (the TAB equation
  with an exponential size decay; `k1`, `k2`, `WeTransition`, the TAB
  constants from `TABCoeffs` when present), `PilchErdman` (`B1`, `B2`) or
  `ReitzKHRT` (Kelvin-Helmholtz stripping into child parcels and
  Rayleigh-Taylor breakup; children join the cloud and move in the same
  step from the breakup point, as in OpenFOAM) or `SHF` (bag,
  multimode and shear breakup with drawn product sizes, shear breakup
  shedding `corePerc` of the mass as a child parcel; every `SHFCoeffs`
  entry is required, as in v1912);
- `atomizationModel none`, `blobsSheetAtomization` (`B`, `angle`) or `LISA`
  (`Cl`, `cTau`, `lisaExp`, `injectorDirection`, both
  `SMDCalculationMethod`s; flash boiling from the liquid's vapour
  pressure): injected parcels start as liquid core (`liquidCore` 1), feel
  no drag and are not broken up until they atomize; the ambient pressure
  is the mean cell pressure at the start of the step and the injected
  volume flow comes from the `coneNozzleInjection` profile (atomization
  is refused with other injection models or more than four injectors);
- every spray field (`d0`, `position0`, `sigma`, `mu`, `liquidCore`,
  `KHindex`, `y`, `yDot`, `tc`, `ms`, `injector`, `tMom`, `user`) written
  and read on restart, the cloud summary with D10, D32, Dmax and the liquid
  penetration.

Not yet: `flowType pressureDrivenVelocity`, `stochasticCollision`, the other
injection models of SprayCloud and the CHEMKIN reader (convert the
tutorial's `chemkin/` files with `chemkinToFoam` and set `chemistryReader
foamChemistryReader`).

## OpenFOAM 13 Lagrangian library (kinematicParticleCloud)

OpenFOAM 13's new Lagrangian library (`libLagrangianCloud`, the
incompressibleFluid TJunction tutorial) runs as the `kinematicParticleCloud`
function object, with `cloudAge` after it. The cloud reads
`constant/Lagrangian/<cloud>/{physicalProperties,LagrangianModels}`,
`system/Lagrangian/<cloud>/{LagrangianSchemes,LagrangianSolution}` and the
`0/Lagrangian/<cloud>/{U,d}` fields, and writes cell, face, faceTri,
coordinates, U, d and age to `<time>/Lagrangian/<cloud>` after each write
time's step, as OpenFOAM 13 does. Supported: `patchInjection` with a
`numberRate` Function1 (OpenFOAM 13's random streams and patch area search),
`SchillerNaumannDrag`, `linear` tracking with `maxTimeStepFraction`,
`maxCellLengthScaleFraction` and `nCorrectors`, Euler ddt, implicit
`Sp(D,U)`, `cell` or `cellPoint` interpolation of the carrier velocity,
`escapeVelocity` and `reboundVelocity` (e, mu) conditions, U sources
`carrier` and `uniformFixedValue`, d sources `distribution` and
`uniformFixedValue`. Anything else is refused by name, as are decomposed
runs, moving meshes, compressible or field-viscosity carriers and restarts
from written particles. The `LagrangianDistribution` (PDF and CDF of d, U
or age at the write times) and `cloudSurfaceDistribution` (the same of the
particles injected on or crossing a patch, summed over the run) function
objects write OpenFOAM 13's raw `.xy` files, with optional scalar weight
fields; `faceZone` and `faceSet` selections and restarts of
cloudSurfaceDistribution are refused. The full TJunction tutorial runs with
`-strict`.

### Coupled parcel cloud (parcelCloud fvModel)

The same library's coupled parcel cloud, `#includeModel
parcelCloud(name=<cloud>)` in `constant/fvModels` (the fluid/stackPlume
tutorial), runs in a single-region transient `fluid` case. The cloud moves
at the start of each time step (the first PIMPLE iteration, before the
continuity equation) and its momentum source enters the carrier's momentum
equation through cellPoint accumulation. As in OpenFOAM 13 with
`outerCorrectors off`, the source reaches only the first PIMPLE iteration:
the cloud clears its carrier equations at the start of every iteration and
moves only in the first. Beyond the function-object cloud it supports the
`number` field with a `flowRateNumber` source (`massFlowRate` or
`volumetricFlowRate`, any `uniformSize`), the `rho` field
(uniform), `distributionDiameter` with a `normal` distribution, the
`gravity` and `turbulentDispersion` models (`Cmu`, `maxDiscreteEddies`),
explicit `Sp(D,Uc)`, `stickVelocity` walls and patch-group entries in the
field files, and writes number, rho, fractionTurb, tTurb and Uturb as well.
It needs `accumulationSchemes` cellPoint, `outerCorrectors off` and
`nCorrectors 0`; a multi-region, steady, moving-mesh, decomposed or
multicomponent case is refused by name. The full stackPlume tutorial runs
with `-strict`; with upwind convection and tight solvers its flow and
particles match OpenFOAM 13 to 1e-11 after 4 steps.

## Validation

`tests/lagrangian/foundation_stack_plume_cloud_validation.sh <build-dir>`
(about 4 s) runs the parcelCloud fvModel on the foundationStackPlumeFlow
gate's 9-block stackPlume flow, with the stack's mass flow rate raised to
4 kg/s so that the momentum source shows, for 10 steps with
nOuterCorrectors 1 (all fields) and 2 (U); the flow and every particle field
match stored OpenFOAM 13 results to 1e-13 (cell, face and tet labels
exactly), and a run with 4.4 kg/s must fail.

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

`tests/lagrangian/uncoupled_kinematic_validation.sh <build-dir>` runs
uncoupledKinematicParcelFoam (v1912 has no tutorial) on the same hopper
with a compressible carrier: `hePsiThermo` air and nonuniform `U`, `T` and
`p` written from the cell centres. Laminar, kEpsilon and kOmegaSST
(`stochasticDispersionRAS`) cases, kEpsilon with `gradientDispersionRAS`,
all to 0.1 s, and a restart from OpenFOAM's
0.05 s output match parcel by parcel bit for bit (the gate allows 1e-9),
with the carrier fields and every step's cloud summary; a run with the
Sutherland coefficient changed by 0.1% must fail.

`tests/lagrangian/heterogeneous_validation.sh <build-dir>` (about 20 s)
runs reactingHeterogenousParcelFoam on the rectangularDuct tutorial
(magnetite parcels oxidising in hot air, kOmegaSST, `gradientDispersionRAS`,
patch injection) with the mesh coarsened to 30x8x4 cells, a fixed 0.02 s
step and linear solvers converged to 1e-14: the tutorial's cloud,
shrinking parcels (`constantVolume false`, `hRetentionCoeff 0.5`), each
for 50 steps, and a restart from OpenFOAM's 0.5 s output. Every parcel
(temperature, Cp, `F0`, the solid fractions, density, position, velocity),
the carrier fields, the cloud sources, the reaction mass and every step's
cloud summary match OpenFOAM to 1e-13 (the gate allows 1e-9, sources
1e-8). A run with `D12` changed by 0.1% must fail.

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

`tests/lagrangian/simple_reacting_validation.sh <build-dir>` runs
simpleReactingParcelFoam with the verticalChannel tutorial's settings
(water droplets sprayed at 40 m/s into hot air, semi-implicit two-way
coupling, kOmegaSST with `stochasticDispersionRAS`, `calcFrequency 10`,
`maxTrackTime 5`) on a 25 x 400 x 10 mm channel of three blocks (11 x 40
x 4 cells, walls instead of the symmetry planes): v1912 diverges on the
tutorial's own mesh at the first iteration (potentialFoam leaves a
non-conservative flux at its skewed inlet junction, and the unbounded
multivariate upwind scheme drives T below zero; VelaCFD reproduces that
too). Over 30 iterations (three cloud evolutions) with the linear solvers
converged to 1e-14 the carrier fields agree with OpenFOAM to ~1e-10, the
cloud sources to ~1e-7 and the cloud summaries to ~1e-9, with explicit
sources and after a restart from OpenFOAM's iteration 10 as well; a 0.1%
change of the injection temperature and the dispersion model turned off
must fail the comparison.

`tests/lagrangian/coal_validation.sh <build-dir>` runs coalChemistryFoam
on the simplifiedSiwek tutorial (coal and limestone clouds, kEpsilon with
`stochasticDispersionRAS`, PaSR with the tutorial's CH4/H2 mechanism, P1
radiation with cloud absorption and emission) for 200 steps of 2e-5 s,
with the linear solvers converged to 1e-14 and the ignition source
switched on from the start instead of at 0.1 s, so the gas ignites, the
coal heats up, dries and devolatilises and the chemistry runs. Every
parcel of both clouds (matched by `origId`; one particle counter serves
both clouds, as in OpenFOAM) agrees with OpenFOAM to 1e-11, the carrier
fields and the cloud sources to 1e-11, the per-step summaries to 1e-10,
the heat release and the species to 1e-6 (seulex's step control amplifies
round-off). With devolatilisation 400 times faster the char burns from
1.1 ms: the burnout rate goes as `exp(-E/(R Tc))` and the chemistry's
round-off reaches it at 5e-7, everything else stays within 1e-7. A
restart from OpenFOAM's 2 ms output matches as well, and a 0.1% change of
the limestone's heat capacity or a 0.5% change of the burnout rate
constant must fail the comparison. The ignition case with local time
stepping and steady clouds (parcels reflected at the symmetry plane)
matches for 10 iterations to about 1e-12, the logged time scales
included.

`tests/lagrangian/simple_coal_validation.sh <build-dir>` runs
simpleCoalParcelFoam on a case the gate builds, as v1912 has no tutorial
for it: the simpleReactingParcelFoam gate's channel and steady cloud
controls with the simplifiedSiwek tutorial's thermophysical properties
(laminar chemistry), coal cloud and P1 radiation. Over 30 iterations
(three cloud evolutions, with devolatilisation and a little char burnout)
the carrier fields agree with OpenFOAM to ~1e-10, the cloud sources and
radiation sums to ~1e-7 and the cloud summaries to ~3e-9, after a restart
from OpenFOAM's iteration 10 as well; a 5% change of the burnout rate
constant and a 1% change of the parcel emissivity must fail the
comparison.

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
PilchErdman breakup (0.5 ms) matches to 1e-12 and ETAB (0.26 ms) to 1e-13;
with the tutorial's write control ETAB parts at ~0.07 ms because a parcel
takes a ~1e-21 s sub-step in OpenFOAM only (round-off), ends in another
cell, and ETAB's size jump does not scale with the sub-step, so the gate
writes ETAB every 20 steps. ReitzKHRT (0.5 ms, ~6,000 child parcels) is compared by the carrier (agrees
to 6e-8) and the per-step cloud summary (mass, kinetic energy, phase change
and penetration to 2e-7, D10/D32/Dmax to 1.4e-4, the parcel count exact):
v1912 adds the whole mass stripped since injection to `ms` at every
sub-step, so a ~1e-21 s sub-step that round-off gives only one code moves
the moment a child is made, and the runs part parcel by parcel; `B1` 1%
off moves the summary by 1e-2 and must fail. Atomization
(`blobsSheetAtomization` with `B` 2000, `LISA` with `Cl` 1000 and
`method2`, both with ReitzDiwakar breakup, 0.5 ms; the large constants
keep liquid-core parcels alive for many steps) matches parcel by parcel to
~1e-11; `B` 2020 and `lisaExp` 0.6006 must fail. SHF breakup (chosen
coefficients with bag and shear breakup, ~950 child parcels, 450 K gas,
0.15 ms) matches to ~4e-14; `corePerc` 0.1001 must fail. At 800 K the
small SHF products reach the boiling point, and one that takes a ~1e-21 s
round-off sub-step in OpenFOAM only vanishes there a step early, which
parts the runs through the source-corrected carrier. TAB breakup (both SMD methods, in 450 K gas so the small drops survive)
matches to the same tolerances over 0.15 ms, and `WeCrit` 12.012 instead
of 12 must fail. Later the TAB runs part: a 1e-11 change of the injection
temperature moves OpenFOAM's own TAB run by 1e-2 within 0.3 ms (random
product sizes, drawn against thresholds, amplify round-off).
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

`tests/lagrangian/mppic_inter_validation.sh <build-dir>` runs MPPICInterFoam
with the twoPhasePachuka tutorial's fluids, kEpsilon model, cloud and
boundary conditions on an axis-aligned box (22 x 22 x 66 cm, 11 x 11 x 33
cells, the inlet made from one base face by the tutorial's topoSet and
createPatch), tight linear solvers and a fixed 1 ms step: 50 steps at the
tutorial's water level, 200 steps with the water only 2.5 cm deep (the
parcels cross the interface) and a restart of both codes from OpenFOAM's
0.1 s output. The cloud summaries agree to 1e-8, every parcel to about
1e-10 and the carrier fields to about 1e-9. Must-fail controls (the
interface force coefficient changed by 0.1%, the parcel density by 0.08%)
are detected. It takes about 1.5 minutes.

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
