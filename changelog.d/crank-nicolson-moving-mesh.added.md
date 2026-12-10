- `CrankNicolson` time schemes on moving meshes in `pimpleFoam`, `interFoam`
  and `interIsoFoam` (including the `floatingObject` tutorial's own
  `CrankNicolson 0.5`), matching OpenFOAM v1912: off-centred mesh flux for
  relative fluxes and `movingWallVelocity`, old-time volumes, and the
  mesh-face-velocity `ddtCorr` history. Other solvers still refuse it.
