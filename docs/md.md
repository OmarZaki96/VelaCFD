# Molecular dynamics (mdFoam)

`vela` runs OpenFOAM's `mdFoam` and `mdEquilibrationFoam` cases (the solver
is picked from `application` in `system/controlDict`, or with `-solver`), and
`vela mdInitialise` fills a case with molecules as OpenFOAM's `mdInitialise`
utility does. The case files are OpenFOAM's: `constant/moleculeProperties`,
`system/potentialDict`, `system/mdInitialiseDict`,
`system/mdEquilibrationDict`, `constant/idList` and the cloud in
`<time>/lagrangian/moleculeCloud` (`positions`, `coordinates`, `Q`, `v`,
`a`, `pi`, `tau`, `specialPosition`, `special`, `id`, `origProcId`,
`origId`, `piGlobal`, `tauGlobal`, `orientation1` to `orientation3` and
`cloudProperties`).

Molecules are rigid bodies made of sites (masses and charges). Each step is
the same four-part velocity Verlet with a symplectic rotation as v1912, with
the forces from cell-pair interaction lists built the way OpenFOAM builds
them (every cell pair within the largest cut-off radius). The log prints the
same per-step summary (number of molecules, mass and number density,
momentum, kinetic, potential and total energy per molecule) and, at write
times, the averaged temperature and pressure.

## Supported

- Pair potentials: `lennardJones`, `maitlandSmith`, `azizChen`,
  `exponentialRepulsion`, `noInteraction`, and for the electrostatic
  interaction `coulomb` and `dampedCoulomb`; tabulated from `rMin` to
  `rCut` in steps of `dr` as v1912 does, with `writeTables` writing the same
  tables.
- Energy scaling: `noScaling`, `shifted`, `shiftedForce`, `sigmoid`,
  `doubleSigmoid`.
- Tethers: `harmonicSpring`, `restrainedHarmonicSpring`, `pitchForkRing`.
- `removalOrder` and `potentialEnergyLimit` (overlapping molecules removed
  at start-up), `gravity`.
- `mdInitialise`: zones with `latticeIds`, `latticePositions`, `anchor`,
  `orientationAngles`, `latticeCellShape`, `numberDensity` or
  `massDensity`, `temperature`, `bulkVelocity` and `tetherSiteIds`.
- `mdEquilibrationFoam`: velocities rescaled to `targetTemperature` at
  write times.
- Patches: `wall` (specular reflection), `patch` (molecules leave) and
  translational `cyclic` patches (the periodicCube tutorials of
  mdEquilibrationFoam): molecules cross to the neighbour patch, a tethered
  molecule's anchor moving along, and every molecule interacts with the
  periodic images of the others within the cut-off. As OpenFOAM's referred
  interaction lists, the images are those under each combination of -1, 0
  or +1 times every distinct cyclic separation; only the real molecule of a
  real-image pair takes the force and half the energy (the other side gets
  it from the image of this one). The start-up overlap removal across the
  images removes only real molecules: the one earlier in `removalOrder`, or
  for the same order the one with the larger `origId`.

## Not supported yet

Refused with a message (`io::refuse`): rotational `cyclic` patches and the
other coupled patches (cyclicAMI, cyclicACMI, cyclicSlip), `wedge`, `symmetry`
and `processor` patches, and decomposed (`-parallel`) runs. The cloud runs on
the host, serially, somewhat faster than OpenFOAM (nanoNozzle: about 9 s
per step against 12.5 s).

## Matching facts (v1912)

- `mdInitialise` seeds its random generator from the clock, so OpenFOAM's
  own velocities and orientations differ from run to run. VelaCFD seeds it
  with 0; the positions do not depend on it and match OpenFOAM exactly.
- Tether and gravity forces are added to the accelerations when the forces
  are computed, but the accelerations are overwritten in the next move, so
  they act only in the first step after start-up (the tether energy still
  counts in the potential energy).
- The overlap removal at start-up compares each molecule only with the last
  molecule of its cell, because of where the loop sits in v1912.
- OpenFOAM orders the interaction lists by its octree, VelaCFD in ascending
  cell order, so force sums differ in round-off. Molecular dynamics
  amplifies round-off: runs agree to about 1e-12 after 500 steps and diverge
  after a few thousand, as two OpenFOAM builds would.

## Validation

`tests/lagrangian/md_validation.sh <build-dir>` (needs an OpenFOAM v1912
installation) compares VelaCFD with OpenFOAM on `tests/lagrangian/mdBox`
(a tethered fcc argon solid under liquid water with dissolved argon,
Lennard-Jones with and without shifting, Maitland-Smith with doubleSigmoid
scaling and written tables, damped Coulomb with shiftedForce, gravity, walls
and an outlet) and on the nanoNozzle tutorial (110,000 water molecules):

- `mdInitialise`: molecule count, positions, coordinates, ids, tether
  positions and `constant/idList` identical; nanoNozzle's mean kinetic
  energy within 2% of OpenFOAM's (it is about 0.2%).
- `mdFoam` on mdBox for 400 steps, `mdEquilibrationFoam` for 200 steps, a
  restart of both codes from OpenFOAM's output, and nanoNozzle for 2 steps,
  all from OpenFOAM's initial state: the step summaries and every cloud
  field within 1e-9 relative (they are within 3e-13 for mdFoam);
- the periodicCubeArgon tutorial for 200 steps, the same in a 1.3% smaller
  box with `potentialEnergyLimit 2e-21` (the overlap removal drops the 469
  molecules of a layer that overlaps its periodic images) for 100 steps,
  and periodicCubeWater for 50 steps, within 1e-9 (in practice about
  1e-11), with a must-fail control (Ar-Ar epsilon changed by 1e-6).
- A run with the O-O epsilon changed by 1e-6 must differ, and a repeated run
  must give the same files.
