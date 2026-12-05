- The 3D thermal baffle (`compressible::thermalBaffle`, the thermalBaffle
  region model) in `buoyantSimpleFoam`, `buoyantPimpleFoam`,
  `rhoSimpleFoam` and `rhoPimpleFoam`: the solid region is extruded from
  the baffle faces (written to `constant/<region>/polyMesh` in OpenFOAM's
  order), solved with a heat source `Q` before the fluid's energy
  equation and coupled to both sides. Validated against OpenFOAM v1912 on
  the whole circuitBoardCooling tutorial. `mappedWall` patches now count
  as walls for wall functions and wall distance.
