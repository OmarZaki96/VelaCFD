- `probes` on moving meshes follow OpenFOAM v1912's `fixedLocations`. By
  default (true), the cells holding the points are found again after each
  mesh motion. Before, the start cells were always kept, which is what
  `fixedLocations false` does. `fixedLocations false` no longer stops
  `-strict` runs (the sloshingTank tutorials).
- `surfaces` on moving meshes are cut again on the moved mesh before each
  write, as in v1912. Before, patch surfaces were written at their start
  positions, and planes stayed where they first cut the mesh.
- `triangulate false` on a patch surface no longer raises a notice. False
  is v1912's default, and it is what VelaCFD writes.
- Validated by `tests/functionObjects/moving_sampling_openfoam_validation.sh`.
  The sloshingTank2D3DoF tutorial's wallPressure surface now matches v1912
  to 6e-11.
