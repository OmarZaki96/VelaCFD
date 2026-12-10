- fireFoam `reactingOneDim` pyrolysis regions: solid reactions (explicit
  or integrated with the `ode` chemistry solver's `seulex`),
  column mesh motion (`moveMesh`), in-depth radiation and the
  `fixedIncidentRadiation` temperature condition, with the gas frozen or
  coupled to the solved gas through `compressible::turbulentTemperatureRadCoupledMixed`,
  the panel's emissivity (`solidAbsorption` walls of grey fvDOM),
  `mappedFlowRate` and `totalFlowRateAdvectiveDiffusive`. Validated
  against v1912 on simplePMMApanel, its restart, a wood/char panel and a
  coarse oppositeBurningPanels (about 1e-12).
