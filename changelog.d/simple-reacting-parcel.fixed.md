- kOmegaSST and kOmega update the `omega` boundary coefficients before
  `grad(omega)`, as OpenFOAM: a `turbulentMixingLengthFrequencyInlet` now
  sees the current `k` there.
- `flowRateInletVelocity` keeps the file's `value` until its first update,
  as OpenFOAM (restarts no longer re-evaluate it with `rhoInlet`).
- Steady species equations have no time derivative.
- The reacting parcel solvers log `T gas min/max` over the boundary values
  too, and write no `lagrangian` files for an empty cloud.
