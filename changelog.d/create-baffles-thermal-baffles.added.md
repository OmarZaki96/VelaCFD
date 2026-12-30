- `vela createBaffles` with controlDict `libs (thermalBaffleModels)` writes
  `thermalBaffle1D` and `thermalBaffle` patch fields in OpenFOAM's own form,
  extrudes the 3-D baffle's region mesh (with v2412's mapped offsets), and
  writes wall functions in their library form, so circuitBoardCooling runs
  from its own Allrun. The v1912 log now matches v1912's.
