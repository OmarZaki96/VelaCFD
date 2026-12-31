- fireFoam: walls with `externalWallHeatFluxTemperature` (or OpenFOAM 13 and
  14's `externalTemperature`) outside a pyrolysis region were never updated
  and kept their starting temperature. `qr` on such a wall was ignored too,
  and is now refused.
