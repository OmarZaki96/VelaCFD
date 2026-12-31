- OpenFOAM 13/14 clouds: `liquidEvaporation` now reads `condensation yes`
  (the vapour flux may go negative, so drops grow in humid gas; it was
  always clamped at 0, leaving drops 3% too small in the gate case) and uses
  the liquid mole fraction in the surface vapour concentration.
  `localInteraction` entries that name a symmetry, wedge or cyclic patch now
  leave it with its own behaviour unless they give a matching `patchType`,
  as OpenFOAM 13/14 do (Vela applied the interaction; parcel velocities were
  up to 0.09 m/s off). A wrong `patchType` is refused.
