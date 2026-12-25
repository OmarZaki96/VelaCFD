- OpenFOAM 14's `coded` field function, for internal fields and for
  `functionalFixedValue` patches: `evaluate` sets `field` from the cell
  or face centres `C` and the time `t`, using OpenFOAM 14's named
  dimensions (`velocity(1, 0, 0)`, `rate(2, 0, 0)`, ...). Dimensions are
  not checked. incompressibleFluid/pipeCyclic now sets up its swirl with
  only VelaCFD.
