- OpenFOAM 13 waves: `waveAlpha` and `waveVelocity` inlets driven by
  `constant/waveProperties`, the `isotropicDamping` and `verticalDamping`
  fvModels, `pressureInletOutletVelocity` `tangentialVelocity` as a
  Function1 of time (also in `totalPressure` and `prghTotalPressure`),
  `CrankNicolson ocCoeff` as a Function1, and the `waveForcing` fvModel
  (fixed `lambda`, static meshes). The OpenFOAM 13 wave, waveSubSurface
  and forcedUpstreamWave tutorials match OpenFOAM 13 (gate `of13Waves`).
