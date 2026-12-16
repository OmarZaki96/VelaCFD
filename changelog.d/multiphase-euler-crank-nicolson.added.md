- multiphaseEulerFoam cases run with the `CrankNicolson` ddt scheme,
  matching OpenFOAM v1912 to round-off on the bubbleColumn and
  damBreak4phase tutorials (CrankNicolson 0.9, ~1e-9), including v1912's
  per-use advance of each `ddt0(...)` and `ddtCorrDdt0(...)` field and its
  alpha sub-cycle resetting the phase fractions' old-old levels. Restarts
  read and write the `ddt0(...)`, `ddtCorrDdt0(...)`, `U.<phase>_0`,
  `alpha.<phase>_0` and `phi.<phase>_0` files, in both directions with
  OpenFOAM; the phase fluxes are written `oriented` with the phase model's
  patch types, as for twoPhaseEulerFoam.
