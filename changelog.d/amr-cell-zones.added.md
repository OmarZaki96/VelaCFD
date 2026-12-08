- `dynamicRefineFvMesh` on meshes with cellZones (kept through refinement
  and unrefinement, as OpenFOAM v1912 does), so MRF zones and zone-based
  fvOptions work with adaptive refinement; refined meshes are written
  with their zones.
