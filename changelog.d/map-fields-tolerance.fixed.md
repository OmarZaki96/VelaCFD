- `mapFields` function object: overlaps below 1e-6 of a cell's volume are
  dropped and the weights normalised before summing, as OpenFOAM's
  meshToMesh does; mapped values were up to 1e-7 (relative) off in cells
  with sliver overlaps.
