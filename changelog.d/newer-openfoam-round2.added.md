- More cases from newer OpenFOAM releases run unchanged: v2412 library names, solar-load model names,
  `multiphaseEuler::alphaContactAngle`, and entries OpenFOAM itself never reads (probes `name`,
  scalarTransport `write`, `enabled` in function-object fvOptions, alpha controls left in `PIMPLE`) no
  longer fail `-strict`.
- OpenFOAM Foundation VoF cases (incompressibleVoF, incompressibleMultiphaseVoF): per-phase
  `physicalProperties.<phase>` with `phaseProperties`, the `interfaceCompression` scheme, the new alpha
  controls (`nCorrectors`, `nSubCycles`, `MULES { nIter }`), `contactAngleProperties`, and
  `surfaceFieldValue` with `patch <name>`.
