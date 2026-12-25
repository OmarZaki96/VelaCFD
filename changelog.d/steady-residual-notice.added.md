- Steady SIMPLE runs (simpleFoam, rhoSimpleFoam, buoyantSimpleFoam,
  buoyantBoussinesqSimpleFoam) that reach their end time without meeting
  `residualControl` end with an advisory notice: the fields still above
  their targets, their last initial residuals, which are no longer falling,
  and what to try (run longer, or solve those fields more tightly). It is
  printed once, only when the case sets residualControl, and never counts
  as an error under `-strict`.
