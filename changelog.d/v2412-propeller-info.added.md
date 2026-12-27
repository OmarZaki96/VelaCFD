- `propellerInfo` function object (OpenFOAM v2412, used by the v2412
  propeller tutorial): open-water coefficients J, KT, 10 KQ and eta0 in
  `propellerPerformance.dat`, and at write times the velocity on a sample
  disk as `wake.dat`, `axialWake.dat` and a vtk disk surface, with URef a
  Function1 or the object's own disk-mean axial velocity
  (`functionObjectValue`). Matches v2412 on the propeller tutorial and on
  the new `propellerInfo2412` gate. `rotationMode MRF` is refused by name.
