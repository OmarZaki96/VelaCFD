- OpenFOAM 13 non-conformal couples on static meshes are stitched exactly as
  OpenFOAM 13 stitches them (patch intersection, coupled face areas and
  centres, original-face remainders with edge and error corrections), instead
  of the approximating `cyclicAMI` pair; gate `foundationNonConformal`.
- Jump conditions (`fanPressureJump`, `fixedJump`, ...) on OpenFOAM 13
  non-conformal couples, OpenFOAM 13's wall-cell fractions for epsilon and
  omega wall functions on partly covered walls, and restarts from OpenFOAM
  13 output of stitched cases; gate `foundationNonConformal` gains a fan +
  kEpsilon transient case.
