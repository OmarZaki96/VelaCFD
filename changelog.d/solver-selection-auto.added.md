- `solverSelection auto|exact` (fvSolution solver entry, or `VELA_SOLVER_SELECTION`): with `auto`, now
  the default, GAMG pressure solves switch on `krylovAcceleration` (symmetric systems of at least 10000
  cells solved to `relTol` 0.02 or tighter, as PIMPLE's p and pFinal) and magnitude face weights (from
  2 million cells), reported as a notice. Smaller or looser systems keep OpenFOAM's iteration path bit
  for bit; `solverSelection exact;` restores it everywhere.
