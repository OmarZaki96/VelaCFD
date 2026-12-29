- `vela decomposePar` takes OpenFOAM v2412's method `structured` (the layer
  of cells next to the given patches split by an inner simple/hierarchical
  method, then carried through the mesh) and `-fields` (fields over the
  existing processor meshes), prints geomDecomp's 1/2D-direction warnings,
  and writes `mappedField` patch fields in v2412's form. The v2412 fireFoam
  panel tutorials' decomposition steps now run with only Vela.
