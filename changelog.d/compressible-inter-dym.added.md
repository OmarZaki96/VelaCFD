- `compressibleInterDyMFoam`: compressibleInterFoam on a moving mesh, with
  its own dilatation, alpha sources and pressure equation, CorrectPhi with
  the start-of-step divergence, and the mesh-face velocity Uf, as in
  OpenFOAM v1912. Validated on the `sloshingTank2D` tutorial
  (`tests/multiphase/compressible_dym_openfoam_validation.sh`).
