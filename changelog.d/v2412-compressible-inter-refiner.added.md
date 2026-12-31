- OpenFOAM v2412 compressibleInterDyMFoam cases with `dynamicRefineFvMesh`
  now run instead of being refused. After each mesh change the flux is
  corrected as in v2412, and merged cells keep the mean of their children's
  `K`. A refining step and a coarsening step match v2412 to about 1e-10.
