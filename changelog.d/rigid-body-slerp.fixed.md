- rigidBodyMotion moves the mesh points with OpenFOAM's septernion slerp
  operation for operation (quaternion pow through acos and exp), which is
  ill-conditioned for the small rotations of a time step: the moved points
  of OpenFOAM 13's floatingObject were 1e-8 off, now identical. VoF
  solvers keep the momentum transport's mixture viscosity current after
  every alpha solve, so the viscous force on a moving body between outer
  correctors matches OpenFOAM (gate `of13FloatingBody`).
