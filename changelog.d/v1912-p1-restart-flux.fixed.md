- Restarted v1912 cases with P1 radiation read the wall flux `qr` from the
  start time, as OpenFOAM does. A wall temperature condition that uses `qr`
  (`externalWallHeatFluxTemperature`) took zero in the first step before, so
  the wall temperature and `G` were wrong after a restart. Restarted cases
  also write the current `valueFraction` of `MarshakRadiation` walls.
