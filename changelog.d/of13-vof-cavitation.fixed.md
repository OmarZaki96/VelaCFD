- OpenFOAM 13 `incompressibleVoF`: on the first time step of a run the
  momentum equation's old density is the density after the alpha
  predictor, as OpenFOAM 13 (it differed when the initial velocity was not
  zero).
