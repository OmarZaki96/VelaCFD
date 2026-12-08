- `variableHeatTransfer` and `tabulatedHeatTransfer` (interRegion heat
  transfer between overlapping regions) in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam`: a Nusselt correlation of the neighbour fluid's
  flow, or a 2-D table of the two regions' velocities, recomputed every
  time step. Validated against OpenFOAM v1912.
