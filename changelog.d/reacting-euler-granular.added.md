- reactingTwoPhaseEulerFoam cases accept granular particle phases (the
  fluidisedBed tutorials): RAS `phasePressure` and `kineticTheory`,
  `implicitPhasePressure`, and the `Ergun`, `WenYu` and
  `GidaspowErgunWenYu` drags, with `faceMomentum` no and yes. Validated
  against OpenFOAM v1912 to ~1e-7 or better.
