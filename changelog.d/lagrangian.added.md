- Lagrangian particle tracking on the GPU (OpenFOAM's barycentric tet
  tracking) and icoUncoupledKinematicParcelFoam cases
  (`velaIcoUncoupledKinematicParcel`, or `vela` with `application
  icoUncoupledKinematicParcelFoam`): a kinematic cloud with manual
  injection, sphere drag, gravity, cell and cellPoint interpolation, wall
  rebound, stick and escape, and restarts from OpenFOAM's cloud files.
  Validated parcel by parcel against OpenFOAM v1912 on the hopper tutorial
  without collisions (new gate `tests/lagrangian/kinematic_validation.sh`).
- Particle collisions (`collisionModel pairCollision`: soft-sphere
  `pairSpringSliderDashpot` between parcels, `wallLocalSpringSliderDashpot`
  at walls, move-collide sub-cycles, collision records kept and restarted),
  so the hopper tutorials run as they are. Matches OpenFOAM v1912 to
  round-off for the first 0.02 s and stays within OpenFOAM's own scatter
  after that, when the granular flow turns chaotic (new gate
  `tests/lagrangian/collision_validation.sh`).
- DPMFoam cases (`velaDPM`, or `vela` with `application DPMFoam`): a
  coupled kinematic cloud in a laminar incompressible continuous phase,
  with the parcels' volume fraction in the carrier equations and two-way
  momentum coupling; with `localInteraction` patch interactions, the
  dense-suspension drag models (`WenYuDrag`, `ErgunWenYuDrag`,
  `PlessisMasliyahDrag`), the `wallSpringSliderDashpot` wall model,
  cellPoint interpolation on meshes with symmetry patches and the
  `interstitialInletVelocity` condition. Matches OpenFOAM v1912 on the
  Goldschmidt tutorial (new gate `tests/lagrangian/dpm_validation.sh`).
- MPPICFoam cases (`velaMPPIC`, or `vela` with `application MPPICFoam`):
  DPMFoam with an MPPIC cloud: `basic` and `dual` averaging, `explicit`
  and `implicit` packing (`HarrisCrighton` stress, correction limiting),
  `relaxation` damping and `stochastic` isotropy drawing OpenFOAM's random
  numbers. Matches OpenFOAM v1912 on the Goldschmidt tutorial (exact for
  the first steps, then statistically) and the column tutorial (exact for
  1250 steps) (new gate `tests/lagrangian/mppic_validation.sh`).
- Fields are named by their file, as OpenFOAM does, not by the header's
  `object` entry (the MPPICFoam column tutorial's `0/U.air` says
  `object U`).
- Particle injection: any number of injectors, `patchInjection` (random
  points on a patch), `normal` size distributions, and the
  `cellValueSourceCorrection` option of coupled clouds. Matches OpenFOAM
  v1912 exactly on the MPPICFoam column tutorial with two patch injectors
  added (in `tests/lagrangian/mppic_validation.sh`).
- DPMFoam and MPPICFoam cases with a turbulent continuous phase
  (`turbulenceProperties.<phase>`, RAS or LES, as OpenFOAM's phase model:
  `k.air`, `nut.air`, alpha-weighted equations). Validated against
  OpenFOAM v1912 with a kEqn LES carrier on the column with patch
  injectors.
