- `rhoCentralDyMFoam`: rhoCentralFoam on moving meshes (fluxes relative to
  the mesh motion, absolute pressure work, old cell volumes; time step from
  the previous step's Courant number), validated against OpenFOAM v1912 on
  the movingCone tutorial (`tests/compressible/rho_central_validation.sh`).
