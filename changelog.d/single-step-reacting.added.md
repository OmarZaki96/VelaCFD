- The combustion models `EDM`, `infinitelyFastChemistry` and `diffusion` now work
  in the reacting solvers (reactingFoam, rhoReactingFoam,
  rhoReactingBuoyantFoam and OpenFOAM 13 and 14 `multicomponentFluid`), with
  local time stepping and on several processors. They were limited to fireFoam.
