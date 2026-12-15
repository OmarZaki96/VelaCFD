- `vela polyHexcoreMesh` (experimental): Vela's own octree hex-core mesher
  with cut-cell polyhedral walls, agglomeration of small cut pieces and
  prism layers (`addLayers`), configured by `system/polyHexcoreMeshDict`.
  Design in docs/meshing.md; checked by a checkMesh, volume, layer
  coverage and determinism gate.
