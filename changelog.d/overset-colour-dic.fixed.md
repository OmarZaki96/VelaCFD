- Overset solvers on CPU builds keep the multicolour DIC/DILU order again, as
  they did before the natural-order default for meshes below 25k cells
  (#565). With the natural order, overRhoPimpleDyMFoam twoSimpleRotors with
  a symmetry patch drifted 1.1e-8 from OpenFOAM v1912 against the gate's
  1e-8 limit. `VELA_NATURAL_DIC=1` still forces the natural order.
