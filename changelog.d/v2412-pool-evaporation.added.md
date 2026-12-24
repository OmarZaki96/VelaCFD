- icoReactingMultiphaseInterFoam runs the walls of OpenFOAM v2412's
  poolEvaporation tutorial: `externalWallHeatFluxTemperature` with
  `kappaMethod fluidThermo` (the mixture's kappa + Cp mut/Prt), and the
  `wallHeatFlux` and `multiphaseInterHtcModel` function objects
  (`fixedReferenceTemperature` and `localReferenceTemperature`) report on
  them. New gate `v2412PoolEvaporation`.
