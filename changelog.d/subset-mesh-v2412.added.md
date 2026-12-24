- `vela subsetMesh` on OpenFOAM v2412 cases: the subset mesh's
  `polyMesh/pointMesh/boundary`, sets in v2412 form, v2412's log lines and
  mapping warnings, a new patch for a missing `-patch`, the patch types
  v2412 constructs in their own form, and `uniformFixedValue` point patches
  evaluated on points new to the patch. Entries v2412 leaves uninitialised
  on exposed faces are refused. Gate `subsetMesh2412`; all 24 tutorial
  calls the sweep reaches are identical.
