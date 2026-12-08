- In the step after an unrefinement, the gradient's boundary values (in
  the viscous stress term) took the snGrad of `zeroGradient` and `mixed`
  faces from their mapped values instead of the condition, so merged cells
  of unequal size differed from OpenFOAM by about 1e-5.
