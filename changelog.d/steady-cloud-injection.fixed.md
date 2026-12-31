- OpenFOAM 13 and 14 cases with `coneInjection` in a steady or local time
  stepping cloud now inject their parcels. Before, none were added and no
  notice was printed (up to 8% off in H2O in a coal flame). `manualInjection`
  in such a cloud is now an error, as in OpenFOAM.
- Decomposed runs with `manualInjection` in a steady or local time stepping
  cloud no longer stop when a position lies on another processor.
- Decomposed runs with steady clouds or face post-processing of parcels can be
  restarted from a time that exists only in the processor directories.
- OpenFOAM 14 cases that still have OpenFOAM 13's `combustionProperties` and no
  `reactionProperties` run without reactions, as in OpenFOAM 14, with a notice.
