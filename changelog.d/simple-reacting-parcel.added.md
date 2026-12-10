- simpleReactingParcelFoam (`vela` with `application simpleReactingParcelFoam`):
  a steady compressible reacting carrier with a steady two-way coupled
  reacting parcel cloud (`calcFrequency`, `maxTrackTime`, relaxed sources,
  sources read back on restart), validated against OpenFOAM v1912 on the
  verticalChannel tutorial's physics (`tests/lagrangian/simple_reacting_validation.sh`).
- `stochasticDispersionRAS` and the `general` size distribution for
  reacting parcel clouds.
