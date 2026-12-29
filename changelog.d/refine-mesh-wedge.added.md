- `vela refineMesh` refines wedge meshes with a refineMeshDict (the
  multiDirRefinement cell cutter treats wedge patches as ordinary boundary
  patches), as the v2412 nozzleFlow2D tutorial does. Without a dictionary,
  or with hexRef8 refinement, wedge meshes are still refused. Gate
  `refineMesh2412` step wedge.
