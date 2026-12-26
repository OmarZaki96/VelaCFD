- OpenFOAM 13 `sets` function objects (`lineCell`, `lineFace`,
  `lineCellFace`, with `cell` or `cellPoint` interpolation) run decomposed,
  as OpenFOAM 13 does. Each line is tracked across processor patches, point
  values at processor boundaries sum every processor's contributions, and
  the master writes the samples sorted by segment and distance. The sets
  are also written at the start time, as OpenFOAM 13 does. `lineUniform`
  and `cellPointFace` are still refused in decomposed runs. With this, the
  titaniaSynthesisSurface tutorial runs on 4 processors. Gate
  `of13SetsDecomposed`.
