- `inletOutlet` and `outletInlet` conditions whose flux has just changed
  direction now give the gradient from their new coefficients (as
  OpenFOAM's mixed `snGrad`) until they are evaluated again; before, the
  stale stored value was used, e.g. in the velocity gradient of the stress
  term on the step where backflow starts.
