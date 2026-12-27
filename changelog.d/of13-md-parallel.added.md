- Molecular dynamics (`mdFoam`, `mdEquilibrationFoam`, `mdInitialise`) in
  decomposed runs: molecules move across processor patches, the molecules of
  other processors' cells within the cut-off are referred into the force sum
  and the overlap removal, and the step summaries are summed over all
  processors. On OpenFOAM 13's nanoNozzle (4 processors) the clouds agree
  with OpenFOAM 13's decomposed run to 1e-13. decomposePar and
  reconstructPar split and join OpenFOAM 13 clouds (barycentric `positions`,
  kept in the cloud's order).
