- OpenFOAM 13 `compressibleVoF`: the mixture viscosity is refreshed right
  after the phase fraction (`mixture.correct()`), so a film next to the
  region reads the current value; this was a 1.5% film velocity gap.
