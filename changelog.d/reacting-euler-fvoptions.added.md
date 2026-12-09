- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases accept
  `scalarSemiImplicitSource` and `vectorSemiImplicitSource` fvOptions (the
  steamInjection tutorial's injection), with and without `faceMomentum`:
  mass sources enter the continuity error and the pressure equation as in
  OpenFOAM v1912. Validated against v1912 to ~3e-9.
