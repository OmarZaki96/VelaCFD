- v1912/v2412 cases with `radiation off` and `radiationModel P1` (fireFoam
  simplePMMApanel): OpenFOAM still builds P1 there, reads `G` and writes it
  at every write time, but Vela wrote no `G`, so OpenFOAM could not continue
  a run from Vela's files ("cannot find file .../G"). Vela now carries the
  start time's `G` through unchanged and writes it.
