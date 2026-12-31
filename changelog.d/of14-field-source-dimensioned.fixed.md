- OpenFOAM 14 cases with field `sources` (massSource and other fvModels):
  OpenFOAM 14 writes a `turbulentEpsilon`/`turbulentOmega` source's
  `mixingLength` back in dimensioned form (`mixingLength [0 1 0 0 0 0 0]
  0.01`), and Vela stopped with "expected a number" when it continued from
  OpenFOAM's files (multicomponentFluid filter). Both forms are read now.
