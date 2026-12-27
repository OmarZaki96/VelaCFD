- OpenFOAM 13 `flowRateInletVelocity` profiles (`laminarBL`,
  `turbulentBL`, any Function1) now run decomposed when the inlet lies whole
  on one processor, as in the titaniaSynthesisSurface tutorial. An inlet
  split between processors is still refused. The 4-processor tutorial now
  matches OpenFOAM 13's 4-processor run as closely as the serial runs
  match. The gate `foundationInletProfile` gained both cases.
