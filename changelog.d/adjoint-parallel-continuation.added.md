- `adjointOptimisationFoam` runs decomposed (`-parallel`) and continues a
  v1912 shape optimisation from a time with `uniform/updateMethodDict` (the
  `BFGS-continuation` tutorial): mesh points, parametric coordinates and
  the BFGS/SR1/DBFGS/conjugate-gradient state are read, and every cycle
  writes that state per processor in v1912's layout. Matches OpenFOAM v1912
  `-parallel` over both phases to 1e-12 (gate `adjointParallel`).
