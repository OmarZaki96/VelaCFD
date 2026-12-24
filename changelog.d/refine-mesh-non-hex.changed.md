- `vela refineMesh` cuts non-hexahedral cells in a topological refinement
  with the geometric cut, as OpenFOAM does, instead of refusing them, and
  accepts shared-edge cuts within OpenFOAM's snap tolerance (the last cell
  visited sets the edge's cut).
