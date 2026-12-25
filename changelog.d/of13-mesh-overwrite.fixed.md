- OpenFOAM 13 cases: autoPatch, combinePatchFaces, extrude2DMesh,
  mergeOrSplitBaffles, polyDualMesh, removeFaces, splitCells, stitchMesh and
  refineWallLayer overwrite the mesh by default, as OpenFOAM 13 does, and take
  `-noOverwrite` to write it to the next time.
