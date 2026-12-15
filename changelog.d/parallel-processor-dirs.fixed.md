- Decomposed runs wrote some outputs (`fvOptions` state, cloud files,
  registry objects, the fireFoam `0/ph_rgh`, the `hydrostaticPressure`
  function object's fields) into the case root instead of each
  `processor<N>` directory, and read cloud restarts from there.
