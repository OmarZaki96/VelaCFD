- Cases from the ESI releases v2006 to v2406 now get each heat-transfer rule
  from the release that changed it, instead of v1912's rules up to v2212 and
  v2412's from v2306. Silent differences this removes: chtMultiRegionFoam
  solid relaxation and non-orthogonal loop (v2112; heater T 39% of its rise
  off), externalWallHeatFluxTemperature with radiation and layers (v2006,
  v2212; up to 61% off), coupled-wall thicknessLayers (v2112, v2206; up to
  28%), the solar day wrap (v2412 only; was on from v2306), and the dates of
  P1's qr start, fvDOM's 2-D rays, qRadExt, view factors, solar sky terms,
  faceZone shading, SIMPLErho, hPolynomial Tref, the thermal baffle's Q
  output and the specie-sum check.
