- Decomposed restarts with `meanVelocityForce` or `directionalPressureGradientExplicitSource` (all
  OpenFOAM versions) lost the saved pressure gradient: Vela looked for it in the case directory
  instead of the processor directories and started from zero. The processor values of `U` (OpenFOAM
  13/14) and of old-time fields (`U_0`, ...) are now also taken from the files.
