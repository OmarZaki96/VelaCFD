- OpenFOAM 13 and 14 XiFluid on moving meshes: the face momentum rhoUf is
  corrected at the end of each step from the updated density, as OpenFOAM's
  postSolve does. On moving walls it had kept the continuity equation's
  density (kivaTest's piston rhoUf 8e-5 off, the gate's 2-D engine 2e-2; now
  4e-11 and 2e-12).
