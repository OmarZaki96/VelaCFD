- `CourantNo`, `PecletNo`, `streamFunction` and `Q` read OpenFOAM's
  `field` keyword (the flux or velocity they work on), and `reference`
  counts its `offset` as read before its first execution.
