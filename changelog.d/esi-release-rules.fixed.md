- Cases from ESI releases between v1912 and v2412 now get each newer rule
  from the release that introduced it, rather than v1912's rule up to v2306
  and v2412's from there: hConst/eConst `Tref` defaults to `Tstd` (v2012),
  particle tracking (v2012) and its locate shift (v2106), dsmcFoam's random
  draw order (v2006), multiphase Euler alpha bounds (v2012) and phase-pair
  table order (v2106), blockMesh `transform`, `prescale` and vector `scale`
  (v2112), whole-number reals read as labels (v2006), and scalarTransport
  writing its field after solving (v2206). scalarTransport's `tolerance`
  stop now applies only from v2412, not to v2306-v2406 cases. On v2212
  tutorials this fixes rhoPimpleFoam angledDuct (k 12x off), the
  scalarTransport field (24-100% off), DPMFoam Goldschmidt, dsmcFoam
  freeSpaceStream, and multiphaseEulerFoam damBreak4phase.
