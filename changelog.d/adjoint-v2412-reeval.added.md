- adjointOptimisationFoam runs the v2412 topology tutorials' `reEval` cases: a `singleRun` without design variables whose adjoint solver is `active false` and `computeSensitivities false` (primal and objectives only, as v2412).
- Old-style solver entries in `fvSolution` (`U smoothSolver { ... };`, a
  solver name followed by its controls) are read as OpenFOAM reads them, and
  adjointOptimisationFoam no longer checks `constant/dynamicMeshDict` (its
  mesh is static), so v2412's 3DBox topology reEval cases run.
