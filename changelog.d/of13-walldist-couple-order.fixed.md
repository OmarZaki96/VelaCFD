- OpenFOAM 13/14 cases with non-conformal couples: the wall-distance wave
  now crosses the couples in OpenFOAM's order (each cell's stitched faces
  after their original face, each receiving patch taking its neighbour's
  changed faces in face order). Where two walls are equally near, such as
  either side of a baffle beyond its tip, cells now take the same wall
  normal as OpenFOAM; the normal feeds the wall lubrication force.
