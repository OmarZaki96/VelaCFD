- OpenFOAM 13's geometric interface schemes `div(phi,alpha) Gauss MPLIC` and
  `Gauss PLIC <scheme>` (damBreak3D), matching OpenFOAM 13 to round-off.
  Gate `foundationPlic`.
- MPLIC and PLIC on moving meshes (planingHullW3's scheme): the interface
  cells are cut in the moved geometry.
