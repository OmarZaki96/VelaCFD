- Decomposed ESI OpenFOAM v2306+ cases with mesh refinement and a RAS model
  with wall functions (kOmegaSST, kEpsilon and the other omega/epsilon
  models): after a topology change, omega (epsilon) on processor faces is
  now the cells across right after the wall update, as v2306+ does, not the
  mapped values (was 1e-5 off in nut on v2412 damBreakWithObstacle with
  kOmegaSST on 2 processors).
