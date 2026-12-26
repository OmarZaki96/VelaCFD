- OpenFOAM 14 `functionalFixedValue` with the `surfaces` value function (cylinder and sphere surfaces): each patch face takes the default value, blended towards each surface's value by the fraction of the face inside it (OpenFOAM's cut-face areas). A `surfaces` internalField is still refused. Values written back with their dimensions (`defaultValue [] 0;`) are read too.
- OpenFOAM 14's `surfaces` field function, for internal fields and for
  `functionalFixedValue` patches: spheres, finite cylinders, boxes and
  planes, blended in turn by the fraction of each cell (or patch face)
  inside them, measured as OpenFOAM 14 measures cut cells. depthCharge3D
  and incompressibleFluid/ballValve now set up their fields with only
  VelaCFD. A decomposed `functionalFixedValue` patch (written as values)
  reads back.
