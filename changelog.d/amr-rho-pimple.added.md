- `dynamicRefineFvMesh` adaptive refinement and unrefinement in laminar
  `rhoPimpleFoam`, matching OpenFOAM v1912 to 1e-10 over 20 steps (mapped
  `divrhoU` and `rhoUf`, compressible `correctPhi`, mapped thermo fields and
  old-time levels), also when restarting from a refined mesh.
