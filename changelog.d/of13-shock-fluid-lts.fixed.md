- OpenFOAM 13 `shockFluid` cases with local time stepping (biconic25-55Run35)
  now run as OpenFOAM 13 does: rDeltaT comes from the PIMPLE dictionary's
  maxCo (default 0.8), maxDeltaT, minDeltaT and rDeltaTSmoothingCoeff with
  the previous step's fluxes, and the run logs the flow time scales. Viscous
  `shockFluid` runs also take OpenFOAM 13's forms of the maxwellSlipU
  curvature term (muEff applied to the stress), of the energy equation (one
  solve, the thermo corrected once) and of the stress work (the momentum
  matrix flux at the walls).
