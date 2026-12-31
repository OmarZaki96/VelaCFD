- Decomposed overset runs with inverseDistance, trackingInverseDistance or
  leastSquares search only each processor's own cells, so a processor no
  longer holds the whole mesh: on a 460k-cell cylinder on 4 processors, peak
  memory per processor fell from 1.1 GB to 0.66-0.72 GB. Results are
  bitwise those of the whole-mesh search, including donors that OpenFOAM's
  face-cell walk order decides. `VELA_OVERSET_WHOLE_MESH=1` keeps the old
  search; cellVolumeWeight cases still use it.
