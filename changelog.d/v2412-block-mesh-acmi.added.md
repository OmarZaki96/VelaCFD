- `vela blockMesh` builds cyclicACMI couples defined in a v2412
  blockMeshDict, each blockage on the same block faces as its couple, as
  OpenFOAM v2412 does: the duplicate-face warnings, the AMI and coverage log
  of the block topology and of the mesh, and the written `scale` table.
  cyclicPeriodicAMI patches get their v2412 written form (periodicPatch,
  no required match, nTransforms/nSectors/maxIter off their defaults).
  v2412's oscillatingInletACMI2D, oscillatingInletPeriodicAMI2D and
  TJunctionSwitching meshes are identical to v2412's.
