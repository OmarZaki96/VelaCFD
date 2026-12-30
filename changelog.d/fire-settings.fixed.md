- fireFoam: walls with `externalWallHeatFluxTemperature` (or OpenFOAM 13 and
  14's `externalTemperature`) outside a pyrolysis region were never updated
  and kept their starting temperature.
- OpenFOAM 13 and 14 fires: an adjustable time step was limited twice per
  step, and `SIMPLErho`, density relaxation with several outer correctors
  and the species' `Final` relaxation factors were not followed.
- OpenFOAM 13 and 14 turbulence coefficients are read from the dictionaries
  those versions read. OpenFOAM 13 takes `Ck` and `Ce` and all k-omega SST
  coefficients from `LESCoeffs`/`RASCoeffs` or the `LES`/`RAS` dictionary, and
  ignores them in `<model>Coeffs`; Vela now does the same and says so.
- OpenFOAM 13 and 14 cases: `laplacianSchemes` entries that use those
  versions' own names (`laplacian(interpolate(nuEff),U)`,
  `laplacian(DEff,Yi)`, `laplacian(rhoRAtUf,p)`, ...) were not found, and the
  default scheme was used.
- OpenFOAM 13 and 14: dynamicKEqn and thermal wall functions used the
  viscosity of the previous step.
