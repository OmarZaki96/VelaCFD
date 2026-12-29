- `vela checkMesh` takes `-region`, `-regions` and `-allRegions` as OpenFOAM
  v2412 does, and with `-allGeometry` logs and writes the AMI weight sums of
  mapped patches sampled with `nearestPatchFaceAMI`
  (`postProcessing/<region>/checkMesh/*.vtp`). `vela blockMesh` writes such
  patches with the AMI entries v2412 adds (`AMIMethod`, `requireMatch`,
  `restartUncoveredSourceFace`, ...).
