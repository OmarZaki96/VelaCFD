- OpenFOAM 13 (Foundation) incompressible cases with RAS turbulence now
  follow OpenFOAM 13 rather than v1912: its viscous-stress form, kEpsilon's
  epsilon source and bound, kOmegaSST's omega bounds and nut, the epsilon
  and omega wall functions (laminar/log-law by yPlus, no blending by
  default, area-weighted wall cells), the corrected meshWave wall distance,
  `nutMaxCoeff`, and its face-centre formula. pitzDailySteady matches
  OpenFOAM 13 to 1e-11 with kEpsilon and kOmegaSST (it differed by 1e-2 to
  1e-1); gate `foundationRAS`.
- Foundation `semiImplicitSource` fvModels treat the implicit coefficient as
  OpenFOAM 13 does (a sink implicit, a growth explicit; v1912 the reverse).
  The newerFormats gate's Foundation case is now checked against stored
  OpenFOAM 13 results.
