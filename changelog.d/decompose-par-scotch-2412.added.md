- `vela decomposePar` method scotch makes OpenFOAM v2412's split on v2412
  cases (same Scotch library, v2412's graph and calls, `processorWeights`,
  `domains`/`domainWeights`), where it was a different balanced split.
  v2412 gives that split on one Scotch thread (`SCOTCH_PTHREAD_NUMBER=1`).
