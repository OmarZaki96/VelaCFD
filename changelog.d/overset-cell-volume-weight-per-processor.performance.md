- Decomposed overset runs with cellVolumeWeight no longer hold the whole mesh on
  every processor: each processor computes its own cells' overlaps, with the
  other zones' overlapping cells copied in from the processors that own them,
  and replays OpenFOAM's overlap walk from a summary of the overlapping cell
  pairs, so the stencils are bitwise those of the whole-mesh search. On a
  457k-cell cylinder on 4 processors, peak memory per processor fell from
  0.68-1.43 GB to 0.22-1.17 GB at the same run time.
  `VELA_OVERSET_WHOLE_MESH=1` keeps the whole-mesh search.
