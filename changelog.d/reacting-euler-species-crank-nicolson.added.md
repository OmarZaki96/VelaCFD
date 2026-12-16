- reactingTwoPhaseEulerFoam's `CrankNicolson` ddt scheme also covers
  multi-component phases (species equations, including the residual-alpha
  terms) and thermal and interface-composition phase change, matching
  OpenFOAM v1912 on the bubbleColumnEvaporating and steamInjection tutorials
  (~2e-9 or better). Restarts read and write `<specie>.<phase>_0` and the
  species `ddt0(...)` files.
