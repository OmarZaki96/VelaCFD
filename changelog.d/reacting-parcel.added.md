- reactingParcelFoam cases (`vela` with `application reactingParcelFoam`):
  a compressible reacting carrier on p_rgh with one reacting multiphase
  parcel cloud, one-way coupled. Parcels carry temperature, heat capacity
  and composition, heat up with the RanzMarshall correlation and evaporate
  (liquidEvaporation, liquidEvaporationBoil) with OpenFOAM's NSRDS liquid
  properties (H2O, C7H16). Validated on the parcelInBox tutorial
  (`tests/lagrangian/reacting_validation.sh`).
- Multi-component mixtures of hPolynomial/polynomial/icoPolynomial species,
  and the `uniform` size distribution of particle injectors.
