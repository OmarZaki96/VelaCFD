- OpenFOAM 13 multiphaseEuler: the `wallBoiling` fvModel (Lavieville,
  phaseFraction, linear and cosine partitioning; LemmertChawla nucleation
  sites; TolubinskiKostanchuk departure diameter; KocamustafaogullariIshii
  departure frequency; other models are refused by name), `alphatBoilingWallFunction` for both phases,
  `multiphaseExternalTemperature` walls, `LopezDeBertodano` turbulent
  dispersion, tabulated thermophysical properties (`rhoTabulated`,
  `hTabulated`, `tabulated` transport) and a `function1` saturation
  temperature. The wallBoilingIATE tutorial now runs with OpenFOAM 13's
  algorithm (restart over 20 steps within 1e-5 of OpenFOAM 13). New gate
  `of13EulerWallBoiling`.
- OpenFOAM 13 multiphaseEuler reads the phases' `thermophysicalTransport.<phase>`
  files (Fourier, eddyDiffusivity with Prt: the temperature-gradient heat
  flux with OpenFOAM's implicit correction).
