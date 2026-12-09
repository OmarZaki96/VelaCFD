- `overRhoPimpleDyMFoam`: rhoPimpleFoam on moving overset meshes (laminar, kEpsilon and realizableKE;
  correctPhi with overset pcorr rows, cellMask/faceMask masking, rhoUf
  blending, interpolated rAU, dpdt with the mesh flux), validated against
  OpenFOAM v1912 on the twoSimpleRotors tutorial
  (`tests/compressible/overset_validation.sh`, ~5e-10).
