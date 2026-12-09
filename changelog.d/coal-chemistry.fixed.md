- Reacting multiphase parcels write each component's mass fraction of the
  whole parcel (`YH2O(l)` and the like), as OpenFOAM, and read it back so
  on restart; they wrote the fraction within the phase.
- `fixedTemperatureConstraint` and `limitTemperature` take the enthalpy
  of each cell's mixture with multi-component thermo, not the first
  specie's.
- An fvOption outside its time window is no longer reported as unused.
