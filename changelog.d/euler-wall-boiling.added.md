- reactingTwoPhaseEulerFoam cases: wall boiling as in the wallBoiling
  tutorials. The `compressible::alphatPhaseChangeJayatillekeWallFunction` and
  `compressible::alphatWallBoilingWallFunction` alphat walls (RPI
  partitioning with Lavieville, phaseFraction, linear or cosine partitioning,
  LemmertChawla, TolubinskiKostanchuk and Cole), the wall mass and latent
  heat transfer `wDmdt`/`wMDotL`, the `fixedMultiPhaseHeatFlux` and
  `copiedFixedValue` temperature conditions, and the `function1` saturation
  model with `csvFile` tables. Validated against OpenFOAM v1912 on the
  wallBoiling and wallBoiling1D tutorials.
