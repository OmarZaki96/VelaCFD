- OpenFOAM 13 incompressibleVoF rotatingCube (a solidBody zone turning
  inside non-conformal couples, the refiner limited to a `cellZone`) in
  decomposed runs: every process stitches the refined whole mesh after each
  change, and the refiner's `cellZone` may be split between processes. On
  2, 3, 4 and 6 processors (every split direction) the coarse copy matches
  OpenFOAM 13's serial run to 2e-12 over 40 steps and 34 mesh changes. Gate
  `foundationRotatingCube` gains a 3-processor case.
