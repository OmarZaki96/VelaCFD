- OpenFOAM 13 `decomposePar -mesh <name>` (the engine Allruns' swap meshes
  in constant/meshes, beside the decomposed case; a mesh never stitched
  needs no fvMesh/polyFaces), Function1 tables with `units` written in SI,
  turbulentBL's default exponent, and the engine's [CAD] unit in
  decomposePar. XiFluid/engine2Valve2D's parallel Allrun now runs every
  utility with only Vela; its foamRun still refuses the mesh swap in a
  decomposed run.
