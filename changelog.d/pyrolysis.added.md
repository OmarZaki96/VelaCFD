- fireFoam `reactingOneDim` pyrolysis regions with the gas region frozen
  (`solvePrimaryRegion false`): explicit solid reactions, column mesh
  motion (`moveMesh`), in-depth radiation and the
  `fixedIncidentRadiation` temperature condition. Validated against v1912
  on the simplePMMApanel tutorial, its restart and a wood/char panel
  (about 1e-12).
