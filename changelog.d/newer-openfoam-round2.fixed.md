- probes with `fixedLocations false` now sample the cell value whatever the `interpolationScheme`, as
  OpenFOAM v1912 does, instead of being reported as ignored.
- energyTransport fvOptions are switched off by `active false` (v1912's keyword), not by `enabled`.
- `surfaceFieldValue` reads `weightField` for every operation and uses it for `uniformity`, as v1912.
