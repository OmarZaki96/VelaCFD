- OpenFOAM v2412 topological cuttingPlanes and isoSurfaces in decomposed runs
  whatever the processor faces: their tet base points are found as v2412 does
  (the lower processor with both cells' centres, reindexed on the other side)
  instead of being refused when a face's first vertex does not serve, and
  isoSurfaces (topo) are cut on each processor. The propeller tutorial's
  decomposed surfaces now run. Point values of the cuts follow v2412's
  cellPointWeight tet search (tet base points, nearest tet outside the cell):
  the propeller's serial cut values are identical to OpenFOAM v2606's.
  Decomposed volPointInterpolation next to cyclicAMI patches normalises with
  the largest copy of a shared point's interpolated one, as v2412.
