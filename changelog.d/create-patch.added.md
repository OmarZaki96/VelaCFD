- `vela createPatch`: OpenFOAM's createPatch (patches from patches or face
  sets, cyclic neighbour halves reordered, empty patches removed). The
  written polyMesh matches OpenFOAM v1912 on pitzDaily, every patch type
  and 11 tutorial createPatchDicts (tests/utilities/openfoam_validation.sh,
  section createPatch).
