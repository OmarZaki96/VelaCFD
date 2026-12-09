- Euler-Euler phase turbulence: reactingMultiphaseEulerFoam cases accept
  RAS `kEpsilon` and `kOmegaSST` and LES `Smagorinsky` and `kEqn` in each
  phase (v1912's N-phase library), and twoPhaseEulerFoam and
  reactingTwoPhaseEulerFoam cases gain `kOmegaSST` and `kEqn` phases.
  Validated against OpenFOAM v1912 to ~1e-8.
- reactingMultiphaseEulerFoam cases accept turbulent dispersion models
  (`constantCoefficient`, `LopezDeBertodano`, `Burns`, `Gosman`).
