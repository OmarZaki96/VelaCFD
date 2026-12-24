- `vela reconstructPar -latestTime` (and `-time`) on OpenFOAM 13 cases drops
  `0/` unless `-withZero`, as OpenFOAM 13 does, and `extrapolatedCalculated`
  patches are evaluated on read by the field-rewriting utilities.
