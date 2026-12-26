- OpenFOAM 14's `surfaces` field function, for internal fields and for
  `functionalFixedValue` patches: spheres, finite cylinders, boxes and
  planes, blended in turn by the fraction of each cell (or patch face)
  inside them, measured as OpenFOAM 14 measures cut cells. depthCharge3D
  and incompressibleFluid/ballValve now set up their fields with only
  VelaCFD. A decomposed `functionalFixedValue` patch (written as values)
  reads back.
