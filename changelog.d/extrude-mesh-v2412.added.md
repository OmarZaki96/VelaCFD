- `vela extrudeMesh` on OpenFOAM v2412 cases: v2412's log, the addedCells
  set in v2412's hash order, and `constructFrom surface` from legacy VTK
  surfaces with v2412's VTK reader log and `<constant>` names. Gate
  `extrudeMesh2412`; all 7 v2412 tutorial calls that run are identical
  (the three overset cylinder meshes and the NACA0012/climbingRod
  extrusions).
