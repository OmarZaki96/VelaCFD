- OpenFOAM 13 `VoFFilmTransfer` and `filmVoFTransfer` fvModels: in a
  `foamMultiRun` case a `compressibleVoF` region and a `film` region next to
  each other exchange liquid both ways (the VoF alpha, continuity, p_rgh,
  energy and momentum terms; the film's alpha, energy and momentum terms).
  A film surface (`mappedFilmSurface`) can now face a compressibleVoF
  region, and `zeroInletOutlet` is supported. Matches OpenFOAM 13 to 3e-12
  (film) over 5 steps (gate `foundationVoFFilm`).
