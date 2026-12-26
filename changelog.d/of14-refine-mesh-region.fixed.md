- OpenFOAM 13/14 `refineMesh -region <name>` now refines region meshes, the
  `hemisphere` zone generator is supported, OpenFOAM 14 writes hexRef8 files
  in binary when asked and keeps `level0Edge` as a
  `localUniformDimensionedScalarField`. A hotWire-style solid region refines
  identically to OpenFOAM 14.
- Single-precision builds no longer fail on createBaffles' OpenFOAM 13
  surface selections; they now refuse them.
