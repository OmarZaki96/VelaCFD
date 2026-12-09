- `epsilonWallFunction` and `omegaWallFunction` start from the wall cells'
  values, as OpenFOAM does, so a `value uniform 0` written by createBaffles
  no longer triggers bounding at the start; `coupleGroup` entries that
  createBaffles copies into patch fields are accepted.
