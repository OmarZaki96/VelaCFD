- `vela extrudeMesh` and `vela extrudeToRegionMesh` on v2412 cases read
  `controlDict`'s `DebugSwitches` through a dictionary that had already been
  freed (found by AddressSanitizer). It could crash or wrongly refuse a case;
  results were not affected. The fault came in after 0.8.0.
- `vela snappyHexMesh` on OpenFOAM 13 cases with layers read one entry before
  the start of an array for faceZones without patches (found by
  AddressSanitizer). Only a refusal check used the value; results were not
  affected. The fault came in after 0.8.0.
- RAS models with a wall distance (kOmegaSST and its variants, kkLOmega,
  low-Re kEpsilon) on OpenFOAM 13 cases with non-conformal couples read past
  the end of the wall-distance array on the couples' extra boundary faces
  (found by AddressSanitizer). Those values are not used (results are
  byte-identical with any value there), so results were not affected; the
  read could crash a run. The array now covers every boundary face. The fault
  came in after 0.8.0.
