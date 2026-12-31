- `vela extrudeToRegionMesh` on OpenFOAM v2012 to v2406 cases writes the
  mapped walls with a uniform offset where OpenFOAM does, instead of one
  offset per face (every film and panel tutorial of v2212 and v2406 was
  different before), and uses v2412's file layout and extrudeModel log for
  those releases where they already applied.
- `vela extrudeMesh` extrudes surfaces (`constructFrom surface`, the VTK
  reader and the polyline model) on v2206 to v2406 cases as v2412 does;
  they were refused before.
- `vela PDRblockMesh` on OpenFOAM v2012 to v2406 cases builds the outer
  region and writes v2412's log, as those releases do; the outer region was
  left out before, so the v2212 and v2406 PDR tutorials got only the inner
  block.
