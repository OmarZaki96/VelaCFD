- OpenFOAM 13's legacy `mdFoam` and `mdEquilibrationFoam` (`vela -solver
  mdEquilibrationFoam` on a case with no `application`): molecules are read
  from and written to OpenFOAM 13's barycentric `positions` files, so the
  periodicCubeArgon and periodicCubeWater tutorials run and match OpenFOAM
  13. Gate `foundationMd` compares 200 steps of both solvers with stored
  OpenFOAM 13 results.
