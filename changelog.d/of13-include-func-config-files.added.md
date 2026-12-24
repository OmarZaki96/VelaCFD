- OpenFOAM 13 `#includeFunc` reads any configuration file from the case's
  `system` directory or `$FOAM_ETC/caseDicts/functions`, with OpenFOAM 13's
  argument rules (it matched `foamDictionary -expand` on all 93 tutorials
  that use it). Earlier every template but `fieldAverage` and
  `scalarTransport` was skipped with only a warning, so `-strict` did not
  report the missing function objects.
- OpenFOAM 13 function objects `Qdot`, `specieFlux`, `specieAdvectiveFlux`,
  `specieDiffusiveFlux`, `bXiProgress`, `time`, `uniform`, `tr`, `multiply`
  and `layerAverage` (channel395's averaged profiles match OpenFOAM 13).
