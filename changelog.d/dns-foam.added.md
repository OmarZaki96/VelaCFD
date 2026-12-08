- `dnsFoam`: isotropic turbulence in a periodic box, with OpenFOAM v1912's
  random forcing reproduced draw for draw, the `k`/`epsilon`/`U.f` log
  lines and the `graphs/<time>/Ek.xy` energy spectrum. Validated against
  v1912 on the boxTurb16 tutorial (about 2e-13).
- The `cubic` interpolation scheme for convection (`Gauss cubic`), exact
  against v1912 on a graded cavity.
