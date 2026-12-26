- `vela snappyHexMesh` on OpenFOAM v2412 cases: spheroids (`radius (a b c)`),
  `type collection` with `rotation none` transforms, and the layer shrinker
  `displacementLaplacian` with `inverseDistance` now uses v2412's wall
  distance (the faces of the patches not listed take their cell's distance).
  iglooWithFridgesDirectionalRefinement's mesh is identical to v2412's.
