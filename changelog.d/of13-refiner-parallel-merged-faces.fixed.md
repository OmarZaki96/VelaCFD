- Decomposed OpenFOAM 13 refiner runs: after an unrefinement the face
  velocity `Uf` of a merged processor face is interpolated again on both
  sides, as in a serial run (only the side holding the merged cell found the
  face touched, so the other kept its mapped value; up to 1% in `U` a step
  later). `vela reconstructPar` refuses by name the times of a decomposed
  run whose meshes the refiner changed.
