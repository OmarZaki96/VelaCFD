- Multiphase cases from ESI releases between v1912 and v2412 now take each
  newer rule from the release that introduced it. reactingTwoPhaseEulerFoam
  and reactingMultiphaseEulerFoam update kinetic energy in place and use the
  newer pressure work from v2106 (v2106 bubbleColumn T was 1e-3 off, U 6e-2).
  twoPhaseEulerFoam keeps one ddt(alpha1) pressure work for both phases up
  to v2406 (v2306-v2406 cases were 3e-4 off). interFoam-family alpha fluxes
  with CrankNicolson follow v2112 (v2112-v2306 cases were 0.2 off in U).
  interCondensatingEvaporatingFoam uses its newer form from v2006 (v2006-v2212
  cases were 0.1 off); interfaceHeatResistance before v2206 is refused.
  compressibleInterFoam's energy equation, alpha old-old writes with
  sub-cycles and the interFoam density key follow v2012; film injection
  distributions v2112; overInterDyMFoam's initial correctPhi follows each
  release (v2106-v2206 honour `correctPhi`).
