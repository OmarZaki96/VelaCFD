- Adaptive mesh refinement in `pimpleFoam` with turbulence: the RAS models
  `kEpsilon`, `RNGkEpsilon`, `kOmega`, `kOmegaSST` and `SpalartAllmaras`
  and the LES models `Smagorinsky`, `kEqn` and `WALE` (`cubeRootVol`
  delta). Validated against OpenFOAM v1912 on the refined 3-D cavity with
  kEpsilon (1e-12) and kOmegaSST (5e-10).
