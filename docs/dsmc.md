# Direct simulation Monte Carlo (dsmcFoam)

`vela` runs OpenFOAM's `dsmcFoam` cases (the solver is picked from
`application dsmcFoam;` in `system/controlDict`, or with `-solver dsmcFoam`)
and `vela dsmcInitialise` fills a case with its initial cloud as
OpenFOAM's `dsmcInitialise` utility does. The case files are OpenFOAM's:
`constant/dsmcProperties`, `system/dsmcInitialiseDict`, the cloud in
`<time>/lagrangian/dsmc` and the fields `rhoN`, `rhoM`, `dsmcRhoN`,
`linearKE`, `internalE`, `iDof`, `momentum`, `q`, `fD`, `boundaryT`,
`boundaryU` and `dsmcSigmaTcRMax`.

The cloud follows v1912 step by step and draws the same random numbers in
the same order (OpenFOAM's `Rand48` generator, seeded as v1912 seeds it, and
reseeded on a restart), so a VelaCFD run reproduces OpenFOAM's parcels and
fields exactly, not just statistically.

## Supported

- Molecules: any number of species (`typeIdList`, `moleculeProperties`
  with mass, diameter, internal degrees of freedom and `omega`),
  `nEquivalentParticles`.
- `dsmcInitialise`: `numberDensities`, `temperature` and `velocity` per
  cell, Maxwellian velocities and equipartition internal energies.
- `BinaryCollisionModel`: `none`, `VariableHardSphere`,
  `LarsenBorgnakkeVariableHardSphere` (8 sub-cells, no-time-counter
  candidate selection with `dsmcSigmaTcRMax`).
- `WallInteractionModel`: `SpecularReflection`, `MaxwellianThermal`,
  `MixedDiffuseSpecular` (wall temperature and velocity from `boundaryT`
  and `boundaryU`).
- `InflowBoundaryModel`: `none`, `FreeStream` (every non-wall patch, with
  the patch values of `boundaryT` and `boundaryU`).
- Patches: `wall` (the wall model, and the `q` and `fD` wall fluxes),
  `patch` (molecules leave), `symmetryPlane`/`symmetry` (specular), `empty`
  (2-D meshes: motion is kept in the plane), `cyclic` (molecules cross to
  the matching face of the neighbour patch, as in the freeSpacePeriodic
  tutorial; on a rotational cyclic their velocity turns with the patch;
  runs and restarts match v1912 exactly).

## Not supported yet

Refused with a message (`io::refuse`):
`cyclicAMI`/`cyclicACMI`/`cyclicSlip` patches, `wedge` meshes, `processor` patches and
decomposed (`-parallel`) runs. The cloud runs on the host, serially, at
about OpenFOAM's speed.

## Matching facts (v1912)

- OpenFOAM reads ASCII numbers with `strtold` and rounds the long double to
  double, which differs from the correctly rounded value in the last bit for
  about one number in 15000. The cloud reader does the same; reading the
  cloud correctly rounded already changes a few parcels by one unit in the
  last place after the first step.
- Arguments of a function or an operator are evaluated right to left by
  GCC, which fixes the order of the random draws in, for example,
  `vector(sample(), sample(), sample())` (z first) and the barycentric
  samples of `dsmcInitialise`.
- `fixedValue` patches ignore assigning a value to the field, so resetting
  the field leaves them as they were.

## Validation

`tests/lagrangian/dsmc_validation.sh <build-dir>` (needs an OpenFOAM v1912
installation) compares VelaCFD with OpenFOAM on the three non-periodic
dsmcFoam tutorials: `dsmcInitialise` on each, freeSpaceStream (100 steps,
about 64,000 molecules), supersonicCorner (20 steps, about 810,000
molecules, `MaxwellianThermal` walls and a symmetry plane) and wedge15Ma5
(40 steps, 2-D, Larsen-Borgnakke), and a restart of both codes from
OpenFOAM's wedge15Ma5 output. Every cloud file (parcel order, coordinates,
velocities, internal energies, types and ids) and every written field is
identical to the 17 digits written. A run with the N2 mass changed by 1e-6
must differ, and a repeated run must give the same files.
