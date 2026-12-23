- interIsoFoam in the OpenFOAM v2412 dialect (`reconstructionScheme`) now runs on cyclic patches, moving meshes and
  refining meshes (`dynamicRefineFvMesh`), as v2412 does: isoface fluxes and the plicRDF stencil reach across cyclic
  pairs, the advection on a moving mesh uses the sub-cycle volumes, `<alpha>_0` is written with alpha sub-cycles, and
  on a refining mesh the interface is reconstructed before every mesh update and alpha is rebuilt from the mapped
  PLIC planes. plicRDF's first planes now come from the start mesh. Matches v2412's damBreakWithObstacle,
  sloshingTank2D and discInConstantFlowCyclicBCs tutorials to round-off.
