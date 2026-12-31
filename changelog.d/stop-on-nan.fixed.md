- A run now stops with an error when a solution, a Courant number or a
  temperature becomes NaN or infinite, as OpenFOAM does. It went on to the end
  before, and in runs with janaf thermo the upper temperature limit hid the
  NaN. `FOAM_SIGFPE=false` keeps going, as in OpenFOAM v1912 to v2606.
- Reacting cases now stop at input that OpenFOAM stops at, and that was
  accepted before: no species in a cell or at an inlet, mass fraction fields with
  units, `Tlow`, `Tcommon` and `Thigh` out of order, zero Troe temperatures,
  zero table settings, `alphatWallFunction` with `Prt 0`, and unbalanced reactions
  in OpenFOAM 13 and 14 cases. OpenFOAM 14 cases also stop when the mass fractions
  at the start add up to less than 0.999 or more than 1.001.
- OpenFOAM 13 and 14 cases that start with zero `epsilon` or `omega` raise it to
  the limit given by `nutMaxCoeff`, as OpenFOAM does. It was replaced by an
  average of the neighbouring cells, which is v1912's rule.
