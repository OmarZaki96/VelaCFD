- `incompressibleFluid` cases (OpenFOAM 13) with `adjustTimeStep` follow
  foamRun's time step rule: no Courant limit without `maxCo`, and a first
  step from rest is no longer stretched to fit the write times.
