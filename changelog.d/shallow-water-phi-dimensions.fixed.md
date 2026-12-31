- shallowWaterFoam wrote `phi` (and `phi_0`, `ddtCorrDdt0(phi)`) with a volume
  flux's dimensions instead of those of the flux of `hU` ([0 4 -1]), so
  OpenFOAM stopped on incompatible dimensions when it continued a run from
  Vela's files.
