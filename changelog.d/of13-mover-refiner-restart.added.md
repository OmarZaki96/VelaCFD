- OpenFOAM 13/14 runs with a mover and the mesh refiner can now be restarted
  from a refined time: the refinement is replayed at the written initial
  points (`<time>/points0`, OpenFOAM's form, or `<time>/polyMesh/points0`),
  and a solver rebuilt by a refinement on the restart's first step makes
  rho's old level as OpenFOAM 13 does (lazily). An OpenFOAM 13
  floatingObject restarted from OpenFOAM 13's own state at 2 s matches
  OpenFOAM 13's restart to 1e-11.
