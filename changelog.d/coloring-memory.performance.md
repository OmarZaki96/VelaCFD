- Coloured matrices use less memory: the colour-ordered copies no longer
  keep two index arrays that can be worked out from the others, and the
  multicolour DILU slices are only built for matrices that use a DILU
  preconditioner (GAMG levels and Gauss-Seidel smoothers never do). Peak
  memory on 1M-cell pitzDaily (simpleFoam) and damBreak (interFoam) runs is
  6.5% lower, on the CPU and on the GPU; results are byte-identical.
