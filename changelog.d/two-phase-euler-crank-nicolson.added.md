- twoPhaseEulerFoam cases run with the `CrankNicolson` ddt scheme (laminar
  phases), matching OpenFOAM v1912 to round-off on the bubbleColumn tutorial,
  including v1912's per-use advance of each `ddt0(...)` field and its alpha
  sub-cycle resetting `alpha.<phase>`'s old-old level. Restarts read and
  write the `ddt0(...)`, `alpha.<phase>_0`, `U.<phase>_0`, `p_rgh_0` and
  `p_0` files, in both directions with OpenFOAM.
