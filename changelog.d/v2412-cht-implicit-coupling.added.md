- chtMultiRegionFoam runs OpenFOAM v2412's coupled energy solve
  (`turbulentTemperatureRadCoupledMixed` with `useImplicit true`): one
  matrix across the regions, solved once per outer corrector, as in the
  2DImplicitCyclic tutorial. Plain cyclic patches are now allowed in fluid
  regions. Gate `implicitCouplingV2412`, against stored v2412 references.
