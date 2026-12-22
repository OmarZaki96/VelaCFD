- `vela snappyHexMesh`: snapping (implicit feature snapping) and layers
  across rotational `cyclic` and `cyclicSlip` patch pairs, identical to
  OpenFOAM v1912 on the XiDyMFoam annularCombustorTurbine tutorial (also
  with its blade layers on). Layers on faceZones of type baffle are
  accepted when neither side gets layers. Layers on patches that touch the
  cyclics, and explicit feature snapping across them, are still refused.
