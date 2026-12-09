- `potentialFreeSurfaceFoam` cases (single-phase free surface on `p_gh`):
  the `waveSurfacePressure`, `pressureInletOutletParSlipVelocity` and
  `fixedNormalInletOutletVelocity` conditions, the `scale` Function1, and
  `surfaceFieldValue` of volume fields on faceZones of boundary faces.
  Validated against OpenFOAM v1912 on the oscillatingBox tutorial (agreement
  ~1e-14 over laminar, PIMPLE, backward, fixTangentialInflow and kEpsilon
  variants, and the tutorial's own settings with its function objects).
