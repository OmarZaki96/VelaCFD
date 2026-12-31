- OpenFOAM 13 moving meshes with the refiner (a rigidBodyMotion or
  solidBody mover with `topoChanger { type refiner; }`, as in the
  `floatingObject` tutorial) run decomposed: the refiner works on the whole
  mesh at its moved points and the mover's initial points and weights
  follow it. 2- and 4-processor runs of `floatingObject` match OpenFOAM
  13's serial run.
