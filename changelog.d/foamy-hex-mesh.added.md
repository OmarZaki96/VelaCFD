- `vela foamyHexMesh`: a 3-D conformal Voronoi mesher reading OpenFOAM's
  `system/foamyHexMeshDict` (Vela's own algorithm: protecting-ball surface
  sampling, Lloyd smoothing, exact Delaunay predicates, quality repair).
  The v1912 blob, flange and simpleShapes tutorials mesh and pass
  OpenFOAM's checkMesh, which OpenFOAM's own meshes of them fail.
