- `interCondensatingEvaporatingFoam` cases: a liquid and its vapour with
  temperature-driven condensation and evaporation (the v1912 `constant`
  phase-change model), a temperature equation with latent heat, laminar or
  RAS/LES on the mixture. Validated against OpenFOAM v1912 on the
  condensatingVessel tutorial and an evaporating pool (fields within ~1e-9,
  kOmegaSST within ~4e-8), with must-fail and determinism gates
  (`tests/multiphase/condensating_evaporating_openfoam_validation.sh`).
