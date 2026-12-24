- `vela splitMeshRegions` on OpenFOAM v2412 cases: v2412's full log,
  interface `mappedWall` patches with only the `wall` group, label lists and
  dummy region files in v2412's layout. Cyclic faces between two regions
  are refused in every dialect. Gate `splitMeshRegions2412`; all 13
  tutorial calls the sweep reaches are identical.
