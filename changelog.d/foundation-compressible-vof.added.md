- OpenFOAM 13 `compressibleVoF` cases (`phaseProperties`,
  `physicalProperties.<phase>`, `pRef`) run with OpenFOAM 13's numerics:
  MULES controls and limiter, `interfaceCompression`, the OpenFOAM 13
  temperature equation and viscous stress, fvConstraints `bound`, liquid
  (`properties liquid`) thermophysics with `liquidProperties` surface
  tension, fvModels `compressible::VoFCavitation` (Kunz, Merkle,
  Schnerr-Sauer), and the OpenFOAM 13 adjustable time step. Matches OpenFOAM 13 to
  1e-9 or better (gate `foundationCompressibleVoF`).
