- `interFoam` adaptive refinement with `correctPhi no`: the mapped interface
  normal flux `nHatf` is used in the first alpha solve after a change, as in
  OpenFOAM v1912 (matches to 1e-10 through refinement and unrefinement).
