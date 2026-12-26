- `vela snappyHexMesh -parallel` meshes a decomposed case with the serial
  mesher and writes the mesh back decomposed with the case's
  decomposeParDict (a notice says the mesh is the serial one, not
  OpenFOAM's decomposed mesh). `vela topoSet`, `checkMesh` and
  `patchSummary` accept `-parallel` per processor mesh. The v2412
  tutorials that run snappyHexMesh in parallel (motorBike, gap_detection,
  ...) now run with Vela's utilities. Gate `snappyHexMeshParallel`.
- `vela snappyHexMesh -parallel` also works without `-overwrite` and with
  `-fileHandler collated`, and `vela reconstructParMesh` reads v2412
  collated processor data (v2412 sphere_gapClosure runs through its
  collated Allrun).
- Collated processor data keeps global objects (hexRef8's `level0Edge`) as
  one plain file, as v2412 does, and `-opt-switch maxThreadFileBufferSize=`
  / `maxMasterFileBufferSize=` are accepted (they only change write
  buffering). Both v2412 iglooWithFridges tutorials run their collated
  parallel snappyHexMesh with processor meshes identical to the serial route.
- `snappyHexMesh -profiling` is accepted (no timing report), and with
  `-parallel` a ptscotch `-decomposeParDict` falls back to the case's
  `system/decomposeParDict`: v2412 pisoFoam/LES/motorBike's processor
  meshes are identical to the serial route.
