- `vela viewFactorsGen` now follows OpenFOAM v2412 and v2606 when a case has no
  `finalAgglom` (their tutorials no longer run `faceAgglomerate`). Each wall face
  is its own radiating surface, rays are blocked as v2412's ray test blocks them,
  near faces use the v2412 Gauss quadrature, and F, globalFaceFaces and mapDist
  come out in each version's layout. Before, it stopped with "cannot find file
  constant/<region>/finalAgglom". externalSolarLoad and multiRegionHeaterRadiation
  now give the same files as OpenFOAM, byte for byte.
- viewFactor radiation in v2412 and later cases now solves each band on its own
  and sums the bands' fluxes, and leaves out the self view factor, as v2412 does.
  In v2606 cases the direct sunlight (qprimaryRad) is also subtracted, as v2606
  does. Two-band cases such as externalSolarLoad had wall qr up to 230 W/m2 off;
  they now match to 1e-12.
