- The ISAT table with the EDC combustion model and a fixed time step, in v1912
  and v2412 cases: each cell's reaction time is no longer a coordinate of the
  table, as in OpenFOAM. A few cells took another table decision before
  (species off by up to 3e-5 of their maximum).
