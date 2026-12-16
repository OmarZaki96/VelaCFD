- Cloud functions on steady clouds (simpleReactingParcelFoam, simpleCoalParcelFoam, local time stepping):
  `particleTracks` (the verticalChannel tutorial's), `particleErosion`, `patchCollisionDensity` and
  `particleCollector` now write their output as OpenFOAM v1912 does for steady clouds, instead of being
  ignored. `facePostProcessing` stays ignored on steady clouds (OpenFOAM v1912 crashes on it).
