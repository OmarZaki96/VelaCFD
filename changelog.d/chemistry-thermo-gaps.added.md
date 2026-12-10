- Reaction rates: SRI fall-off, chemically-activated (Lindemann, Troe, SRI),
  LandauTeller, Janev, powerSeries and nonEquilibriumReversible reactions,
  matching OpenFOAM v1912 (whose chemically-activated rates read k0 and kInf
  from the same entries).
- Viscosity models `Arrhenius<Newtonian|BirdCarreau|Casson|CrossPowerLaw|HerschelBulkley>`
  scaled by `exp(-alpha (T - Talpha))`; the `energyTransport` function object
  accepts dimensioned coefficients, its `viscousDissipation` fvOption and
  equation relaxation, and registers its temperature for them.
- Thermophysical models: `Boussinesq`, `adiabaticPerfectFluid` and
  `PengRobinsonGas` equations of state and `WLF` transport, in the
  combinations OpenFOAM v1912 builds.
- Combustion models: `diffusion`, `FSD` and `zoneCombustion` in fireFoam,
  `diffusionMulticomponent` in reactingFoam and its relatives.
