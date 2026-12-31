- Moving meshes with wedge patches keep the wedge transforms of the mesh as
  built while the points move, as OpenFOAM does (it works them out only when
  the mesh is built). OpenFOAM 14's incompressibleFluid movingCone moves its
  wedge points by about 1e-11 m, which changed p by 1e-7; it now matches
  OpenFOAM 14 to 2e-12 (gate `of14MovingCone`).
