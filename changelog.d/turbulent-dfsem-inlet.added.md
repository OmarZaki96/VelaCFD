- Boundary condition `turbulentDFSEMInlet` (synthetic eddy method), drawing
  the same eddies as OpenFOAM v1912 so inlet values match to round-off;
  `R`, `L` and `U` from the condition or from `constant/boundaryData`
  (nearest point).
- Boundary condition `turbulentDigitalFilterInlet` (digital-filter and
  forward-stepwise variants), matching OpenFOAM v1912's random inflow,
  including `isContinuous` restarts.
