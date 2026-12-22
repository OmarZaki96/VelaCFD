- reactingMultiphaseEulerFoam cases with single-component compressible
  phases run with the `CrankNicolson` ddt scheme (laminar, without MRF,
  faceMomentum or phase change), matching OpenFOAM v1912 on the laminar
  bubbleColumn tutorial (one or two alpha sub-cycles) and a three-phase
  column (~3e-9). Restarts read and write the scheme's `ddt0(...)` and `_0`
  files in both directions with OpenFOAM.
