- OpenFOAM 13 and 14 `multicomponentFluid` cases with gravity and `heRhoThermo` diffuse the species with
  kappa/Cp (+ alphat), as OpenFOAM's unity-Lewis transport does. They used the viscosity, which put the
  pressure and the species of a small methane fire 4% off. `YiFinal` is used in the last outer corrector.
