- k-epsilon models: a `mapped` epsilon condition on a patch before the
  first `epsilonWallFunction` patch now samples the near-wall cells before
  the wall function sets them, as OpenFOAM's patch-by-patch update does
  (the wallBoiling tutorial's mapped inlet).
