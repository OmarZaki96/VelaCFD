- reactingTwoPhaseEulerFoam cases with two single-component compressible
  phases run with the `CrankNicolson` ddt scheme (laminar, without
  faceMomentum, IATE or phase change), matching OpenFOAM v1912 on the
  laminar bubbleColumn tutorial with e or h energy (CN 0.5, ~5e-8 at 0.1 s,
  the size of v1912's own sensitivity there). Restarts read and write the
  `ddt0(...)`, `U.<phase>_0`, `alpha.<phase>_0`, `p_rgh_0` and `p_0` files,
  in both directions with OpenFOAM.
