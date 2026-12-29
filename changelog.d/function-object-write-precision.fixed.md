- Function object tables honour the object's own `writePrecision`
  (OpenFOAM writeFile), not only the controlDict's. `AMIWeights` reads
  `writeToFile` and `useUserTime`, and `Q` in v2412 cases reads its
  velocity name from `field` (v1912: `U`).
