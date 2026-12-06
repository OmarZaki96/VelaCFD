- Rotational `cyclicPeriodicAMI` (a rotational `periodicPatch`) with
  OpenFOAM v1912's image search and stored `nTransforms` (also `nSectors`,
  `maxIter`), and `cyclicSlip` patches (read as `cyclic`). Validated against
  OpenFOAM v1912 with pimpleFoam on a rotor/stator annular sector whose rotor
  is offset by 7 degrees (static, and turning 52 degrees so the images and
  nTransforms change; fields agree to about 1e-11) and on the
  annularCombustorTurbine mesh with its turbine zone turning.
