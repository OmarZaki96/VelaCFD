- `velocityLaplacian`, `displacementComponentLaplacian` and
  `solidBodyDisplacementLaplacian` mesh-motion solvers
  (`dynamicMotionSolverFvMesh`), validated against OpenFOAM v1912 on the
  moving cone (5e-9) and the turning deforming channel (1e-12).
- `dynamicMultiMotionSolverFvMesh`: one motion solver per cellZone
  (validated against OpenFOAM v1912 on the two-zone deforming channel,
  1e-12).
