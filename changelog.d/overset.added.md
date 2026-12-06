- `overPimpleDyMFoam` cases: transient incompressible PIMPLE on overset
  meshes in motion, with the inverseDistance or cellVolumeWeight stencil
  recomputed after each motion and the interpolated cells coupled into the
  linear solvers through OpenFOAM's extended face addressing; `kEpsilon`,
  `oversetAdjustPhi` and Laplacian mesh motion. Validated against OpenFOAM
  v1912 on the simpleRotor (fields to about 1e-11), cylinder (3e-11) and
  twoSimpleRotors (bit-identical stencils, fields to about 1e-10) tutorials,
  with identical cell types and time steps.
- `overSimpleFoam` cases: steady incompressible SIMPLE on overset meshes
  (laminar or `kEpsilon`), validated against OpenFOAM v1912 on the aeroFoil
  tutorial (identical cell types, fields to about 1e-9).
