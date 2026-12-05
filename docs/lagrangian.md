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
| `velaIcoUncoupledKinematicParcel`, `vela` | `icoUncoupledKinematicParcelFoam` | done, without collisions; validated on the hopper tutorial |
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
- `dispersionModel`, `surfaceFilmModel`, `stochasticCollisionModel` and
  `collisionModel` `none`;
- restarts: the cloud of the start time (`lagrangian/<cloud>/coordinates`
  and the parcel fields, `uniform/lagrangian/<cloud>/` particle count,
  injection and patch-interaction state) is read back, and VelaCFD writes
  the same files OpenFOAM does (the collision fields `f`, `torque`,
  `angularMomentum` and the empty collision records included), so either
  code can continue the other's run.

Refused by name (`unsupported [...]`): steady clouds, `cellValueSourceCorrection`,
other forces, injection models, size distributions and interaction models,
`cloudFunctions`, collision models (planned next), clouds that reach
symmetry, wedge or cyclic patches, cellPoint interpolation of `U` on meshes
with symmetry or wedge patches (point constraints), the pre-v1706
`positions`-only cloud format and `-parallel`.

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

The cloud has no random numbers here, so the comparison is to round-off:
on the CPU backend every written parcel file is text-identical to
OpenFOAM's. A must-fail control (particle density changed by 0.1%) has to
be detected. Clouds with random injection or dispersion (DPMFoam,
MPPICFoam, sprayFoam tutorials) cannot match parcel by parcel; they will be
compared statistically (parcel counts, mass, momentum, and size and
position distributions against several OpenFOAM runs).
