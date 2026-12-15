- `lumpedPointDisplacement` point condition (OpenFOAM v1912 lumpedPointMotion): patches that follow a
  structure of lumped points driven by an external program through files (`system/lumpedPointMovement`,
  forces and moments out, positions and rotations in, lock-file handshake). Validated against OpenFOAM
  v1912 on the building tutorial's set-up, both runs driven by OpenFOAM's own `lumpedPointMovement -slave`.
