- OpenFOAM 14 XiFluid runs stratified gases: `uInhomogeneous` (fu.u) and
  `bInhomogeneous` (ft.b) mixtures, their species equations, the cell-by-cell
  heat of formation and the flame speed's equivalence ratio. The stratified
  tutorial matches OpenFOAM 14 (to round-off with linear schemes). The gas
  energies and densities (`h.u`, `h.b`, `rho.u`, `rho.b`) can be written with
  `writeObjects`.
