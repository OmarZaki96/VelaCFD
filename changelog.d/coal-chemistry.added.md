- coalChemistryFoam (`vela` with `application coalChemistryFoam`): a
  transonic compressible reacting carrier with a coal cloud
  (`constantRateDevolatilisation`, `COxidationKineticDiffusionLimitedRate`
  char burnout, parcel radiation) and a thermo-only limestone cloud
  (`basicThermoCloud`), validated against OpenFOAM v1912 on the
  simplifiedSiwek tutorial (`tests/lagrangian/coal_validation.sh`).
- Cloud radiation in P1: `binaryAbsorptionEmission` with
  `cloudAbsorptionEmission`, `scatterModel cloudScatter`, and the clouds'
  `radAreaP`, `radT4` and `radAreaPT4` fields.
- The legacy transonic pressure equation for compressible reacting solvers
  with clouds (`transonic yes`).
- simpleCoalParcelFoam (`vela` with `application simpleCoalParcelFoam`):
  a steady compressible reacting carrier with a steady coal cloud,
  validated against OpenFOAM v1912 on a channel with the simplifiedSiwek
  coal physics (`tests/lagrangian/simple_coal_validation.sh`).
- Clouds scale (transient) and relax (steady) their radiation sums with
  the `radiation` source term coefficient, and read them back on restart.
