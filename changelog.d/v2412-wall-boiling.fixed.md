- OpenFOAM v2412 cases with wall boiling (`alphatWallBoilingWallFunction` in
  reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam and
  chtMultiRegionTwoPhaseEulerFoam) now follow v2412's rules: the latent heat
  from the liquid enthalpy at saturation, the cell temperature as the liquid
  temperature, film-boiling properties at the wall saturation temperature,
  Jeschar's minimum heat flux without the 0.09 factor (Kmhf default 0.16), and
  the vapour's alphat. The reacting two-phase and multiphase systems clamp the phase
  fractions to [1e-15, 1 - 1e-15], and the wall normal of the cells on a wall comes from
  the face that v2412's wall-distance correction picks. solidQuenching2D now
  agrees with v2412 to ~5e-8 over 20 steps (it was off by 0.3); wallBoiling1D and the
  reactingMultiphaseEulerFoam wallBoiling1D_2phase/_3phase cases to ~1e-11.
