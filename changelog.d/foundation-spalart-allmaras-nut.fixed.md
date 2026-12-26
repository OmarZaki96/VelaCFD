- OpenFOAM 13 and 14 cases with Spalart-Allmaras: nut is now the new nuTilda
  times the fv1 of the nuTilda before the solve, as those versions compute it
  (v1912 and v2412 recompute fv1). OpenFOAM 14's airFoil2D matched only to
  4.6e-10 in nut after one iteration; it now matches to round-off.
