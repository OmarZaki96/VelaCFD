- solarLoad radiation in the buoyant solvers: direct, sky-diffuse and
  ground-reflected sunlight per band on the walls (`qr`,
  `qprimaryRad_<band>`), fixed or calendar-tracked sun, constant,
  fair-weather and theoretical-maximum loads, and v1912's shading rays.
  Validated against OpenFOAM v1912 on the simpleCarSolarPanel tutorial
  (without reflected rays) and four shading cases in
  `tests/heatTransfer/solar_validation.sh`; reflected rays are refused.
