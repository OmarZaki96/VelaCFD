- OpenFOAM 13 `incompressibleVoF` runs OpenFOAM 13's `interfaceCompression`
  scheme and MULES instead of v1912's compression flux, and a single
  `rigidBodyMotion` body moves the mesh points with OpenFOAM 13's septernion
  interpolation: a floating box now matches OpenFOAM 13 to round-off.
