- `refineMesh -parallel` (on the merged case, re-decomposed by parent
  cell) and refineMesh on meshes with cyclicAMI patches; `-debug-switch
  GAMGAgglomeration` is accepted with a notice; coded functions can call
  `sleep()`; finite-area solvers read `system/finite-area/faSchemes` and
  `faSolution` in v2412 cases. The v2412 implicitAMI-nonblocking tutorial
  now runs its whole Allrun.
