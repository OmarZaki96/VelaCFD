- snappyHexMesh now also removes decomposePar's compressed `*ProcAddressing.gz` files when it
  writes a processor mesh, as OpenFOAM does; before, stale addressing was left beside the new mesh
  in cases with `writeCompression on`.
