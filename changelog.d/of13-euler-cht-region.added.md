- OpenFOAM 13 foamMultiRun cases with `multiphaseEuler` fluid regions beside
  solids (`regionSolvers { fluid multiphaseEuler; solid solid; }`) run in
  OpenFOAM 13's multi-region loop: each phase temperature's
  `multiphaseCoupledTemperature` wall and the solid's `coupledTemperature`
  against the sum over the phases, with the multiphaseEuler time-step rule.
  The multiphaseCoolingCylinder2D tutorial now runs (temperatures, velocities,
  pressure and phase fractions within 1e-12 of OpenFOAM 13 over 5 steps with
  tight solvers). New gate `foundationEulerRegion`.
