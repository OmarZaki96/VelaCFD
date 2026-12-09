- Adaptive refinement starting from a `constant/polyMesh` that is itself
  refined (by `refineHexMesh`, with `cellLevel`, `pointLevel` and
  `refinementHistory`): its cells can be unrefined, as in OpenFOAM v1912
  (matches to 1e-10, also on restart).
