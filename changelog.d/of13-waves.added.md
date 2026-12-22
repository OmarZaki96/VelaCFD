- OpenFOAM 13 waves: `waveAlpha` and `waveVelocity` inlets driven by
  `constant/waveProperties`, the `isotropicDamping` and `verticalDamping`
  fvModels, `pressureInletOutletVelocity` `tangentialVelocity` as a
  Function1 of time (also in `totalPressure` and `prghTotalPressure`), and
  `CrankNicolson ocCoeff` as a Function1. The OpenFOAM 13 wave and
  waveSubSurface tutorials match OpenFOAM 13 (gate `of13Waves`).
