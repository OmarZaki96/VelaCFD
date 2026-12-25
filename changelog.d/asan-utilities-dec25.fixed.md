- `vela extrudeMesh` and `vela extrudeToRegionMesh` on v2412 cases read
  `controlDict`'s `DebugSwitches` through a dictionary that had already been
  freed (found by AddressSanitizer). It could crash or wrongly refuse a case;
  results were not affected. Not in any release before 0.9.0.
- `vela snappyHexMesh` on OpenFOAM 13 cases with layers read one entry before
  the start of an array for faceZones without patches (found by
  AddressSanitizer). Only a refusal check used the value; results were not
  affected. Not in any release before 0.9.0.
