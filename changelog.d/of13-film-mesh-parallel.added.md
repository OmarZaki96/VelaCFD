- OpenFOAM 13 `subsetMesh -region` and, in decomposed cases, `subsetMesh
  -parallel` and `extrudeToRegionMesh -parallel` (each kept or extruded cell
  stays on its processor), and `reconstructPar` of a region's uniform files.
  The multiRegion/film/hotBoxes Allrun now runs on 12 processors with only
  Vela and matches OpenFOAM 13's decomposed run to 1e-11.
