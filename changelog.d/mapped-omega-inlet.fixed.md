- k-omega SST models: a `mapped` omega condition on a patch before the
  first `omegaWallFunction` patch now samples the near-wall cells before
  the wall function sets them, as OpenFOAM's patch-by-patch update does
  (wallBoiling with kOmegaSST phases: 5e-4 to 6e-7 against v1912).
