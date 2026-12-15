- OpenFOAM 13 (Foundation) cases with RAS turbulence now follow OpenFOAM 13
  rather than v1912: its viscous-stress form, kEpsilon's epsilon source and
  bound, the epsilon wall function (laminar/log-law by yPlus, area-weighted
  wall cells) and its face-centre formula. pitzDailySteady matches OpenFOAM
  13 to 1e-12 (it differed by 1e-2); gate `foundationRAS`.
