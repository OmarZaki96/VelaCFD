- Solvers free the mesh's host copy of its face and cell geometry when the
  time loop starts (the solver's own arrays hold the same values) and copy
  it back only if something asks for it. Peak memory on 1M-cell cases on a
  CPU build drops by about 6% (pitzDaily 3-D 2.65 to 2.50 GB, damBreak 3-D
  2.84 to 2.69 GB); results are byte-identical.
