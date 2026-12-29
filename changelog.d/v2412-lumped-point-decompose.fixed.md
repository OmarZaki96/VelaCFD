- `vela decomposePar` and `vela renumberMesh` (also `-parallel`) now write
  `lumpedPointDisplacement` point patches as OpenFOAM v2412 does (controllers,
  `dataWritten` on the owner patch, the externalFileCoupler log lines), and
  `renumberMesh` keeps point fields' processor patches. The v2412
  `lumpedPointMotion/building/steady` tutorial's `Allrun.pre` runs with only Vela.
