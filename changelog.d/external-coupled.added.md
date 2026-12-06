- The `externalCoupled` function object in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam`: file-based exchange of patch values with an
  external program (lock-file handshake, `initByExternal`,
  `calcFrequency`, the stop actions, `fixedValue` and `mixed` patches,
  patch geometry files). Validated against OpenFOAM v1912 on the
  externalCoupledHeater tutorial and a solids case with a mixed patch,
  including the exchanged files. The tutorial's `energyCoupling` loops
  are refused by name.
