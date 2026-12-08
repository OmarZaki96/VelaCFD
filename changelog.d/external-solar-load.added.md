- viewFactor radiation with several bands and with a solarLoad model inside
  (`useSolarLoad`, the externalSolarLoad tutorial): each band's absorbed
  direct and reflected sunlight joins that band's wall fluxes, as v1912.
- solarLoad reflected rays (`useReflectedRays true`): specular reflection
  from `opaqueReflective` walls in v1912's discrete directions,
  written as `qreflective_<band>`. The simpleCarSolarPanel tutorial now
  runs with its reflected rays.
- `externalWallHeatFluxTemperature` on multi-region outer walls (power,
  flux and coefficient modes, layers, emissivity, relaxation).
- `thermalInertia` in `turbulentTemperatureRadCoupledMixed` (serial runs).
- Validated against OpenFOAM v1912: the externalSolarLoad tutorial, the
  car tutorial with reflections and new wallSolids/wallSolidsInertia CHT
  cases (4e-9 or better, each with a must-fail control).
