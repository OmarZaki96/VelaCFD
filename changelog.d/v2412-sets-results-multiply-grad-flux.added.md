- OpenFOAM v2412 `sets` output and results: one buffered raw file per set
  (`<set>_<scalars>_<vectors>.xy`), and `average`/`min`/`max`/`size`
  results per set and over all sets for `valueAverage` and the like.
- `multiply` of vectors and tensors (scalar times vector or tensor, outer
  product of two vectors) with v2412's log lines, and `grad` of the flux
  `phi` (or another surfaceScalarField), as OpenFOAM v2412.
