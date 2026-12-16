- `reactingHeterogenousParcelFoam`: reactingParcelFoam with a heterogeneous reacting cloud, solid parcels whose
  components react with the carrier's O2 (`MUCSheterogeneousRate`, e.g. magnetite oxidising to hematite). Solids with
  `defaultCoeffs no` read their properties from `<name>Coeffs`. Matches OpenFOAM v1912 to 1e-13 on the rectangularDuct
  tutorial (`tests/lagrangian/heterogeneous_validation.sh`).
