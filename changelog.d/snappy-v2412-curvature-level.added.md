- `vela snappyHexMesh` reads v2412's `curvatureLevel` on refinement
  surfaces and their regions. As in v2412, each triangle's level comes from
  the measured surface curvature, which is zeroed around sharp edges and
  above the ignore level. Small-feature refinement then refines the cells
  that hold triangle centres, using v2412's cell-tree search. The
  block_with_curvature tutorial now gives v2412's mesh and log exactly.
