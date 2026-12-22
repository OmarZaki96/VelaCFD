- OpenFOAM 13 non-conformal couples on static meshes are stitched exactly as
  OpenFOAM 13 stitches them (patch intersection, coupled face areas and
  centres, original-face remainders with edge and error corrections), instead
  of the approximating `cyclicAMI` pair; gate `foundationNonConformal`.
