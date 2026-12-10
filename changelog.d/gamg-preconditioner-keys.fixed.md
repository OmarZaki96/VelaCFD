- `-strict` no longer flags `tolerance`, `relTol`, `maxIter` and `minIter`
  of a GAMG preconditioner as unread: OpenFOAM v1912 reads them too (and
  always runs `nVcycles` V-cycles), as in the `nozzleFlow2D`,
  `cavitatingBullet` and `damBreak4phaseFine` tutorials.
