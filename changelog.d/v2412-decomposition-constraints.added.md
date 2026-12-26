- `vela decomposePar` on OpenFOAM v2412 cases takes the `geometric`
  decomposition constraint (surface, box, sphere and cylinder selections,
  `grow`) and `preserveBaffles`, splitting the constrained regions with
  Scotch as v2412 does, and the `-dry-run` option, which writes v2412's
  report and `cellDist.vtu`. `vela foamToVTK` on a v2412 case with no time
  directories selects `constant`, as v2412 does. The
  decompositionConstraints/geometric tutorial now gives v2412's files.
