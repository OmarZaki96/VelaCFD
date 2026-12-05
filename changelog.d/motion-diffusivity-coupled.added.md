- The `inverseDistance` motion diffusivity works through cyclic patches and
  in decomposed runs, and `inverseVolume` in decomposed runs (validated on
  the deforming channel on 4 processes).
- Laplacian mesh motion in decomposed runs where a cyclic patch meets the
  processor faces or is split between processors (processorCyclic).
