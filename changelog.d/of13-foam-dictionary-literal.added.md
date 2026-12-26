- `vela foamDictionary` in OpenFOAM 13 cases takes `-writePrecision` and,
  without `-expand`, keeps `$variables`, `#calc` and an `#include` of a file
  not written yet as written when it prints or rewrites an entry, as
  OpenFOAM 13 does. The engine2Valve2D Allmesh now builds the same meshes as
  OpenFOAM 13 with only Vela.
