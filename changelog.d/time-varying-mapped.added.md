- `timeVaryingMappedFixedValue` boundary condition (scalars and vectors):
  `constant/boundaryData` samples mapped to the faces with v1912's
  `planarInterpolation` (same jitter and Delaunay triangulation) or
  `nearest`, interpolated in time, with `setAverage` and `offset`. Runs
  `simpleFoam/pitzDailyExptInlet`; new gate `mappedInlet`.
