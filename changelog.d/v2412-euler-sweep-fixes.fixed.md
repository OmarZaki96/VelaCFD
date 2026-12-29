- OpenFOAM v2412 Euler-Euler cases: Moraga lift clamps Re and Sr to their ranges (v1912's
  min-then-max order pinned both to the upper bounds); twoPhaseEulerFoam and
  reactingTwoPhaseEulerFoam with Crank-Nicolson and alpha sub-cycles keep alpha's old-old level
  across the sub-cycles, as v2412's subCycleField does (the run drifted by 3e-2 within 4 steps);
  reactingMultiphaseEulerFoam with alpha sub-cycles and several outer correctors starts each later
  corrector's first sub-cycle from the solution before the phase-fraction clamp.
