- OpenFOAM 14 rigid-body meshes with the refiner (for example
  incompressibleVoF/floatingObject) no longer stop with "topoChange14: wrong
  weights" in decomposed runs: each body's and the exterior's point weights
  are now carried through each mesh change, and every processor takes its
  part of each list. A 2-processor run now equals the serial run.
