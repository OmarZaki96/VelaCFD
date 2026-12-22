- Lagrangian clouds run decomposed (`-parallel`) as v1912 does (checked on
  sprayFoam and reactingParcelFoam): parcels cross processor boundaries
  mid-step, per-processor random numbers, shared master draws,
  injection-cell ownership by the highest processor, `cellPoint`
  interpolation summed over shared points, and whole-cloud summaries. Gate
  case `aachenBombSpray` compares every processor's parcels with
  OpenFOAM's. Pair collisions and MPPIC clouds stay refused in decomposed
  runs.
