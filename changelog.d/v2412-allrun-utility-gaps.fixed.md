- `refineMesh -parallel` (on the merged case, re-decomposed by parent
  cell) and refineMesh on meshes with cyclicAMI patches; `-debug-switch
  GAMGAgglomeration` is accepted with a notice; coded functions can call
  `sleep()`; finite-area solvers read `system/finite-area/faSchemes` and
  `faSolution` in v2412 cases. The v2412 implicitAMI-nonblocking tutorial
  now runs its whole Allrun.
- `redistributePar -reconstruct` over root times that already exist, with
  each processor's `uniform/` linked to the root's (the v2412
  mesh/parallel/filter Allrun now runs with only Vela); collated
  `decomposePar` writes a processor's missing cloud field as v2412 does
  (`0()`), and the reconstructParClouds2412 gate checks its
  redistribute, collated and control cases again.
