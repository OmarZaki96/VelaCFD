- Compressible OpenFOAM 13 (`solver fluid`) cases with internal energy now
  match OpenFOAM 13 to round-off: effective diffusivity kappa/Cpv + alphat,
  the pressure corrector keeps the continuity-equation density, and the
  turbulence model's laminar viscosity uses the thermo density. The
  fluid/prism tutorial was 2e-3 off in T after one step. New gate
  `foundationPrism`.
