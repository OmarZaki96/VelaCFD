- `vela createPatch` and `vela topoSet` read a mesh stored in a time
  directory (the latest up to the start time, as OpenFOAM does) instead of
  constant/polyMesh; `vela subsetMesh` refuses such a mesh. createPatch's
  log prints the new patches' dictionaries in OpenFOAM's form (scalars at
  the stream precision, list tokens spaced).
