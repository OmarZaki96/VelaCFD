- `dynamicRefineFvMesh` on meshes with `cyclic` or `cyclicSlip` patches,
  translational or rotational: partner faces are split with their neighbours and 2:1
  consistency holds across the coupling, as in OpenFOAM v1912; restarts
  from a refined cyclic mesh work both ways between OpenFOAM and VelaCFD.
