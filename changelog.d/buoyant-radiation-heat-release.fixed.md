- Radiation in buoyant reacting cases (OpenFOAM 13 and 14 `multicomponentFluid`) and in reactingParcelFoam
  takes the flame's heat release into the emission (`EhrrCoeff`), as OpenFOAM does. It was left out, which
  put the incident radiation of a small methane fire with `EhrrCoeff 0.2` 24% off.
- OpenFOAM 13 and 14 reacting cases with gravity use the heat capacity of the last thermodynamic update at
  heated walls, as OpenFOAM does, and not that of the species just solved.
