- `vela snappyHexMesh -parallel` meshes a decomposed case with the serial
  mesher and writes the mesh back decomposed with the case's
  decomposeParDict (a notice says the mesh is the serial one, not
  OpenFOAM's decomposed mesh). `vela topoSet`, `checkMesh` and
  `patchSummary` accept `-parallel` per processor mesh. The v2412
  tutorials that run snappyHexMesh in parallel (motorBike, gap_detection,
  ...) now run with Vela's utilities. Gate `snappyHexMeshParallel`.
