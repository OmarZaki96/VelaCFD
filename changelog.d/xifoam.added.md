- `XiFoam` cases: premixed turbulent combustion with the Weller b-Xi
  flame wrinkling model (`heheuPsiThermo` with `homogeneousMixture` or
  `inhomogeneousMixture`, absolute enthalpy and the unburnt-gas enthalpy,
  constant or Gulders laminar flame speed, unstrained / equilibrium /
  transport Su and fixed / algebraic / transport Xi models, ignition
  sites), the `multivariateSelection` convection scheme and the bounded
  `01` forms of the limited schemes. Validated against OpenFOAM v1912 on
  moriyoshiHomogeneous (~1e-12 over 200 steps with upwind enthalpy
  convection).
