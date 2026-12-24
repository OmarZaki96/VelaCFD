- OpenFOAM 13 cases take the turbulent Prandtl number from
  thermophysicalTransport only (1 when the file is absent), as OpenFOAM 13
  does; a `Prt` left in the momentumTransport model coefficients is no longer
  used (DLR_A_LTS: T 1.4% -> 2.5e-4 of OpenFOAM 13 after one step).
