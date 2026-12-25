- OpenFOAM 13 dense-particle clouds (MPPIC damping and packing) take their
  predictor step and injection on the device, and the cloud's volume
  fraction, void fraction and flux fields are built there from per-cell
  parcel lists. injectionChannel copies 0.53 MB to the device and 0.36 MB
  back per step instead of 7.6 MB and 4.6 MB; results are unchanged.
- OpenFOAM 13 XiFluid copies only the ignition-source cells to the host
  each step. Results are unchanged.
