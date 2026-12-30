- snappyHexMesh (OpenFOAM 14): points restored after merged patch faces are
  undone now get point level -1 in `pointLevel`, as OpenFOAM 14 writes them
  (its hexRef8 no longer restores stored levels). The OpenFOAM 14 log also
  has its extra blank lines before the distributor and mesh mover lines.
