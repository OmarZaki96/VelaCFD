- Two-phase `reactingMultiphaseEulerFoam` cases (`basicMultiphaseSystem`,
  pure laminar phases): per-phase MULES fraction transport with `limitSum`,
  v1912's explicit-drag pressure corrector without partial elimination, the
  phase/mixture Courant number, and the `prghTotalPressure` boundary
  condition. Validated against OpenFOAM v1912 on the laminar bubbleColumn
  tutorial in `tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh`.
