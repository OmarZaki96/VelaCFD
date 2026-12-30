- OpenFOAM 13 and 14 cases with `meanVelocityForce` on several processors:
  the turbulence model, the kinetic energy and the pressure equation's
  time-derivative correction took updated velocities across the processor
  boundaries, where OpenFOAM keeps those of the last solve (`nut` 11% off
  next to the boundary in a coarse channel).
- `compressible::alphatJayatillekeWallFunction` in OpenFOAM 13 and 14 cases on
  several processors: the run stopped with an MPI error when a processor
  had no face on the wall.
