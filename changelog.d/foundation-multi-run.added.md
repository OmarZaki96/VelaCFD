- OpenFOAM Foundation multi-region cases (`foamMultiRun` with `regionSolvers`) run as chtMultiRegionFoam
  or chtMultiRegionSimpleFoam: `constSolidThermo` solids, `coupledTemperature`, `thermophysicalTransport`
  (eddyDiffusivity `Prt`), `constant/<region>/pRef`, region gravity and the `heatSource` fvModel.
- `#neg` in dictionaries (the negated number or variable).
- `vela splitMeshRegions -defaultRegionName <name>` (OpenFOAM Foundation) names the regions outside every cell zone.
