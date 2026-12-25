- Less memory per cell, with identical results: GAMG solvers and
  preconditioners with the same settings on one matrix structure (`p_rgh`,
  `p_rghFinal`, `pcorr`) share one hierarchy, DIC-only GAMG levels keep no
  colour-ordered coefficient copy, a static mesh keeps no GAMG
  re-agglomeration records, and the OpenFOAM 13 wave models use the mesh's
  geometry instead of a copy. A 353k-cell wave3D case peaks at 1.13 GB
  instead of 1.44 GB.
