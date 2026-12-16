- fvSolution `cache { grad(U); }` is honoured as in OpenFOAM v1912: a cached
  gradient is reused while its field is unchanged, including after a
  coefficient update that re-evaluates boundary values
  (`pressureInletOutletVelocity`). DTCHull (kOmegaSST, LTS) now matches v1912
  to round-off; the free-surface gate runs it on a coarse snappy mesh.
- DTCHullMoving (sixDoF hull) is gated on the same coarse mesh (3 steps, 1e-8).
