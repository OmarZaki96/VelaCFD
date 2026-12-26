- Steady solidFoam now stops when the `SIMPLE` `residualControl` is met, as
  OpenFOAM does, instead of always running to `endTime`.
- `externalWallHeatFluxTemperature` in solid regions reads `h` and `q` as
  constant PatchFunction1s (`h constant 10;`, as the v2606 tutorials write
  them).
