- OpenFOAM 14 wave start fields: an `internalField` of type `waveAlpha` or
  `waveVelocity` is the wave phase fraction or velocity at the field's time
  (as OpenFOAM 13's setWaves), and `waveAlpha`/`waveVelocity` patches without
  a `value` start from their cells, as OpenFOAM 14. OpenFOAM 14's
  floatingObjectWaves now runs.
