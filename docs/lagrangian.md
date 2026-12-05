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
| | `DPMFoam`, `MPPICFoam` | planned |
| | `sprayFoam` | planned, after the reacting solvers |

```bash
vela -case hopperInitialState              # application icoUncoupledKinematicParcelFoam
velaIcoUncoupledKinematicParcel -case c -cloud myCloud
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
- `particleForces`: `sphereDrag` (implicit) and `gravity`;
- `injectionModels`: one `manualInjection` with a `fixedValue` size,
  `parcelBasisType fixed`, `number` or `mass`; parcels are placed with
  `particle::locate` from their cell centre, and move over their share of
  the injection step first, as in OpenFOAM;
- `patchInteractionModel`: `standardWallInteraction` (`rebound` with `e`
  and `mu`, `stick`, `escape`, `none`) or `none`; parcels reaching a
  non-wall patch leave the domain, as in OpenFOAM;
- `collisionModel` `none` or `pairCollision` (soft-sphere DEM, below);
- `dispersionModel`, `surfaceFilmModel` and `stochasticCollisionModel`
  `none`;
- restarts: the cloud of the start time (`lagrangian/<cloud>/coordinates`
  and the parcel fields, `uniform/lagrangian/<cloud>/` particle count,
  injection and patch-interaction state) is read back, and VelaCFD writes
  the same files OpenFOAM does (the collision fields `f`, `torque`,
  `angularMomentum` and the collision records included), so either code
  can continue the other's run.

Refused by name (`unsupported [...]`): steady clouds, `cellValueSourceCorrection`,
other forces, injection models, size distributions and interaction models,
`cloudFunctions`, other collision models, clouds that reach
symmetry, wedge or cyclic patches, cellPoint interpolation of `U` on meshes
with symmetry or wedge patches (point constraints), the pre-v1706
`positions`-only cloud format and `-parallel`.

## Particle collisions (pairCollision)

`collisionModel pairCollision` is OpenFOAM v1912's soft-sphere model:
each time step is split into move-collide sub-cycles (as many as the
stiffest contact needs, from `collisionResolutionSteps`, the largest
speed and the smallest parcel), each a half-step velocity update, a
straight-line move, the contact forces and a second half-step. Supported:

- pair model `pairSpringSliderDashpot` (Hertzian spring, dashpot `alpha`
  and `b`, Coulomb slider `mu`, `useEquivalentSize`/`volumeFactor`,
  `forceRampTime`);
- wall model `wallLocalSpringSliderDashpot`, with properties per wall
  patch; wall contacts are found on the wall faces near the parcel's cell,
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

Refused: other pair and wall models (`wallSpringSliderDashpot`),
cohesion between parcels, a `U` field name other than `U`, and meshes with
cyclic or processor patches (no referred particles yet).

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
be detected. Clouds with random injection or dispersion (DPMFoam,
MPPICFoam, sprayFoam tutorials) cannot match parcel by parcel; they will be
compared statistically (parcel counts, mass, momentum, and size and
position distributions against several OpenFOAM runs).
