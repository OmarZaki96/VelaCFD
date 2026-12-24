- OpenFOAM 13 non-conformal couples on moving meshes in `incompressibleFluid`
  (pimpleFoam): stitched again after every move with OpenFOAM 13's mapping of
  the face fields and the mesh flux, and the `nonConformalError` faces that
  carry the mesh-flux mismatch (with `movingWallSlipVelocity` on moving
  walls); mixerVessel2D matches OpenFOAM 13 to round-off. Gate
  `foundationNonConformal` gains a rotating case.
