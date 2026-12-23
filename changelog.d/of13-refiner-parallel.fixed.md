- Decomposed OpenFOAM 13 refiner runs: the face velocity `Uf` on processor
  faces a change touches is interpolated with the cell across, mapped
  fluxes keep their sign where a processor orients a face against the
  whole mesh, the processor patches are evaluated after a change (v1912's
  stale mapped values are kept for v1912 cases only), and the point maps,
  split points and master faces of a change reach each processor. These
  runs now match the serial ones.
