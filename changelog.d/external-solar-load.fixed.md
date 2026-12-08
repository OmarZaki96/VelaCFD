- Coupled temperature walls with `thicknessLayers`: the reference value is
  now the neighbour's wall temperature, as v1912 (it was the neighbour's
  cell temperature).
- solarLoad shading: faces are split into triangles from their largest
  internal angle as OpenFOAM does (the shorter-diagonal rule disagreed on
  some warped quads).
