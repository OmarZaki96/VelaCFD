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
