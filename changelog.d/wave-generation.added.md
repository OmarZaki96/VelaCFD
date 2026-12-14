- interFoam wave generation, matching OpenFOAM v1912: the `waveVelocity` and
  `waveAlpha` boundary conditions with all the
  `waveModels` (StokesI, StokesII, StokesV, cnoidal, streamFunction,
  solitary, Grimshaw, McCowan, irregularMultiDirectional) and
  `shallowWaterAbsorption`; the `waveMaker` point patch for flap, piston and
  multi-paddle wave makers and solitary paddles; and the
  `multiphaseMangrovesSource` / `multiphaseMangrovesTurbulenceModel` fvOptions.
  The interFoam `laminar/waves` tutorials are validated against v1912
  (`tests/multiphase/waves_openfoam_validation.sh`).
