- OpenFOAM 13 cases on moving meshes run decomposed with `correctPhi`: the
  mesh-motion flux correction (pcorr) is pinned at the pressure reference
  cell on one process, as OpenFOAM 13 does, not at the first cell of every
  process (which gave results that depended on the decomposition, 1e-6
  relative).
