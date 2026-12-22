- Function objects in the VOF solvers (interFoam family, multiphaseInterFoam,
  driftFluxFoam, ...) can use the mass flux `rhoPhi`, as in the v1912
  waterChannel tutorial (`surfaceFieldValue` on patches and face zones).
  Validated by `tests/multiphase/vof_function_objects_openfoam_validation.sh`.
