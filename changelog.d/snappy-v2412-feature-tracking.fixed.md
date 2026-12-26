- `vela snappyHexMesh` on v2412 cases follows explicit feature edges with
  v2412's particle tracking (its cell locate, tet-face hit tolerance and
  stuck-track counter), so feature edges lying on mesh faces refine the
  same cells as v2412: snappyMultiRegionHeater's mesh is now identical
  (it differed from the first feature refinement on).
