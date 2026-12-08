- rhoPimpleAdiabaticFoam cases (`velaRhoPimpleAdiabatic`, or `vela` with
  `application rhoPimpleAdiabaticFoam`): transient weakly compressible,
  isentropic flow for low Mach number aeroacoustics. Validated against
  OpenFOAM v1912 on the rutlandVortex2D tutorial (new gate
  `tests/compressible/adiabatic_validation.sh`).
- sonicLiquidFoam cases (`velaSonicLiquid`, or `vela` with
  `application sonicLiquidFoam`): transient laminar flow of a liquid with
  constant compressibility. Validated against OpenFOAM v1912 on the
  decompressionTank tutorial (new gate
  `tests/compressible/sonic_liquid_validation.sh`).
- `backward <coefficient>` ddt scheme: the fixed `ddtCorr` coupling
  coefficient (ddtPhiCoeff) of OpenFOAM v1912.
