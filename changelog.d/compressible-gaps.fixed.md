- The pressure flux of the transonic pressure equation (rhoSimpleFoam,
  rhoPimpleFoam and sonicFoam cases) no longer includes the explicit
  correction of a corrected convection scheme (`linearUpwind`, `LUST`) on
  `div(phid,p)`: OpenFOAM adds that correction as a source only.
- Boundary conditions that name a flux (`phi` keyword: `inletOutlet`,
  `waveTransmissive`, ...) read that flux inside a convection term that
  convects with another one (sonicFoam's `div(phid,p)`), as OpenFOAM does.
- rhoCentralFoam: after the density update the wedge and symmetry patches
  of rho take the new cell values (OpenFOAM's solve corrects them), so
  axisymmetric (wedge) cases match; and the energy patches are updated
  before the viscous energy matrix is assembled, as OpenFOAM, which matters
  for temperature conditions that depend on psi (`totalTemperature`).
- `acousticDampingSource` reads its fields as OpenFOAM v1912 (`UNames`, or
  `U` with default U) instead of `fields`.
