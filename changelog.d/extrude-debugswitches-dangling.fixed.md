- `vela extrudeMesh` and `vela extrudeToRegionMesh` on v2412 cases read
  `controlDict`'s `DebugSwitches` through a dictionary that had already been
  freed (found by AddressSanitizer). It could crash or wrongly refuse a case;
  results were not affected. Not in any release before 0.9.0.
