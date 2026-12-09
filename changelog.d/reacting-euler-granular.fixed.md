- reactingTwoPhaseEulerFoam cases: the first time step's virtual-mass
  derivative `DUDt` and kinetic energy `K` now see the updated velocity
  conditions (such as `interstitialInletVelocity`), as in OpenFOAM v1912,
  instead of the values read from the start time.
