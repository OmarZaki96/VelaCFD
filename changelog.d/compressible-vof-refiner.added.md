- OpenFOAM 13/14 compressibleVoF now runs with the `refiner` topology
  changer (3-D meshes), following OpenFOAM's rules: the divergence for the
  flux correction is formed before each change and mapped, and the mapped
  rAU, phase densities, mixture density and kinetic energy are kept.
  `correctPhi no` with the refiner is refused for now.
