- fireFoam: `pyrolysisModel thermo` (an inert `heSolidThermo` `pureMixture` panel, heat conduction only, as v1912's
  compartmentFire), `externalWallHeatFluxTemperature` (`mode coefficient`) on the pyrolysis region's patches, and
  mapped region/gas patches with offsets (a panel extruded from an internal baffle). Pyrolysis gate case
  oppositeBurningPanelsThermo matches OpenFOAM v1912 to ~1e-12.
