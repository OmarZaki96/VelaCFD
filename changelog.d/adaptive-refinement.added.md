- Adaptive mesh refinement (`dynamicRefineFvMesh`) in laminar `pimpleFoam`
  and `interFoam` cases: hexahedral refinement and unrefinement with
  OpenFOAM v1912's cell selection, 2:1 balancing, buffer layers and field
  mapping, writing `<time>/polyMesh` with the refinement data. Validated
  against OpenFOAM v1912 on a 3-D cavity (1e-13) and damBreakWithObstacle
  (2e-10), compared by cell position with `tests/solvers/compare_refined.py`.
