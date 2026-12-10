- `overRhoSimpleFoam`: rhoSimpleFoam on overset meshes (laminar,
  kEpsilon and realizableKE; masked momentum predictor, interpolated A and H, faceMask on
  rhorAUf, oversetAdjustPhi), validated against OpenFOAM v1912 on the
  hotCylinder tutorial (`tests/compressible/overset_validation.sh`, ~5e-11).
