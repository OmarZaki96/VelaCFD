- `adjointOptimisationFoam` (first stage): a single-run continuous adjoint
  of steady flow driven by `system/optimisationDict`, with the `PtLosses`,
  `force` and `moment` objectives, the adjoint inlet, outlet, wall and
  far-field conditions, adjoint transpose convection and `surfacePoints`
  sensitivity maps (`pointSensNormal<solver>ESI`, all surface files with
  `writeAllSurfaceFiles`) through the adjoint mesh movement. Laminar and
  `adjointSpalartAllmaras` (with the adjoint eikonal distance
  sensitivities and the `nutUSpaldingWallFunction` adjoint terms).
  Control-point sensitivities of volumetric B-spline morphing boxes
  (`volumetricBSplines`, `volumetricBSplinesFI`, `multiple`), and the
  `steadyOptimisation` shape optimisation loop (steepest descent,
  conjugate gradient, BFGS, DBFGS, LBFGS and SR1 updates, Armijo line search, volumetric B-spline mesh movement). Several adjoint
  solvers per primal (`useSolverNameForFields`), the `partialVolume`
  objective and constrained optimisation (`isConstraint` solvers with the
  `SQP` and `constraintProjection` updates).
  Validated against v1912 on the laminar sbend and naca0012 (drag, lift,
  moment) and turbulent sbend and naca0012 lift tutorials (about 3e-10).
- `wallDist` `method advectionDiffusion` (v1912's Eikonal-like correction
  of the meshWave distance) for the turbulence models that use the wall
  distance.
