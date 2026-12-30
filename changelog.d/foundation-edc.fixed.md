- OpenFOAM 13/14 EDC combustion: version `v2016` limits its coefficients by
  `Ctau` and `Cgamma` as OpenFOAM 13 does; with several outer correctors each
  one integrates the chemistry from the temperature and species of the start of
  the time step; `outerCorrect no` is read.
