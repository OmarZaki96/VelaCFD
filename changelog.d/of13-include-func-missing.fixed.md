- An OpenFOAM 13 `#includeFunc` whose configuration file is not found was dropped without a word; it is now
  reported as ignored (an error with `-strict`). VelaCFD carries the `reconstruct`, `streamlinesLine`,
  `streamlinesPatch`, `patchAverage`, `patchIntegrate` and `patchFlowRate` configurations for runs without an
  OpenFOAM 13 installation.
