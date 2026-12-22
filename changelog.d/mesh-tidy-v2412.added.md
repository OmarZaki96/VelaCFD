- `vela extrudeToRegionMesh`, `vela mergeOrSplitBaffles` and `vela
  collapseEdges` follow OpenFOAM v2412 on v2412 cases: the extrudeModel log,
  uniform mapped offsets, wall-only groups of constructed mapped walls,
  v2412 list layouts, untouched set files and the retired-point order of
  collapseEdges. Gate `meshTidy2412`.
