- `dynamicRefineFvMesh` on meshes with non-hex cells (wedge pipes with
  prisms at the axis): non-hex cells are protected from refinement and
  written to the `protectedCells` cellSet, as in OpenFOAM v1912.
