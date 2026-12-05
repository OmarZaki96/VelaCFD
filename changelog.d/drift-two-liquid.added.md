- `twoLiquidMixingFoam` cases: two miscible incompressible liquids, the
  fraction transported by explicit MULES (with sub-cycles) and diffused
  with `Dab + alphatab nut`, momentum and `p_rgh` as interFoam's without
  surface tension; laminar, RAS or LES. Validated against OpenFOAM v1912
  on the lockExchange tutorial (five variants) in
  `tests/multiphase/two_liquid_openfoam_validation.sh`.
- `driftFluxFoam` cases: two incompressible phases as one mixture, the
  dispersed phase settling with a drift-flux relative velocity (`simple` or
  `general`), mixture viscosity from `plastic`, `BinghamPlastic` or
  `slurry`, and laminar, `kEpsilon` or the new `buoyantKEpsilon` model.
  Validated against OpenFOAM v1912 on the dahl tutorial (nine variants,
  ~3e-10) in `tests/multiphase/drift_flux_openfoam_validation.sh`.
