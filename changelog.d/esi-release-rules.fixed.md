- Cases from ESI releases between v1912 and v2412 now get each newer rule
  from the release that introduced it, rather than v1912's rule up to v2306
  and v2412's from there. Thermo: hConst/eConst `Tref` (v2012),
  hPolynomial `Tref`/`Href` (v2112). Particles: tracking (v2012) and its
  locate shift (v2106), dsmcFoam and triangle random draw order (v2006),
  RosinRammler and normal sampling, manual injection end and cone injector
  shuffle (v2112), injected-particle volume pi/6 (v2212), new parcels'
  step fraction (v2012). Multiphase Euler alpha bounds (v2012) and pair
  table order (v2106). Turbulence: wall-function blending and coefficients
  (v2206), DES family (v2212), Spalart-Allmaras k estimate (v2106), kL
  (v2112), atmospheric wall functions and directionalMeshWave (v2006).
  Finite area point normals (v2112) and skew correction (v2212).
  CrankNicolson's once-per-step ddt0 in every solver (v2012; p 7e-3 off
  on a v2212 cavity), `finalOnLastPimpleIterOnly` (v2006), the cubic gradient limiter
  (v2106), blockMesh `transform`, `prescale` and vector `scale` (v2112),
  whole-number reals read as labels (v2006), scalarTransport writing its
  field after solving (v2206).
- Rules that came only in v2412 or v2312 no longer apply to v2306-v2406
  cases: scalarTransport's `tolerance` stop, combined wall patches for wall
  distance, the finite-area orthogonality test (v2412); the advection-
  diffusion wall-distance source terms (v2312); ACMI area fractions in the
  wall distance (v2406).
- On v2212 tutorials this fixes rhoPimpleFoam angledDuct (k 12x off), the
  scalarTransport field (24-100% off), DPMFoam Goldschmidt, dsmcFoam
  freeSpaceStream, multiphaseEulerFoam damBreak4phase,
  reactingMultiphaseEulerFoam wallBoiling1D_2phase, simpleReactingParcelFoam
  verticalChannel, reactingHeterogenousParcelFoam rectangularDuct and
  sphereSurfactantFoam sphereTransport.
- ESI v2106 to v2411 cases: file headers now carry the `arch` entry (and a note before the class), and zone files the `meta` names list, as those releases write them; zone entries use the v2112 layout from v2112 on.
