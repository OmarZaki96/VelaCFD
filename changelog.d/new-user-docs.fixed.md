- Install and migration docs: the CPU package's download and install commands,
  `openmpi-bin` for `mpirun`, `OMP_NUM_THREADS=1` for decomposed CPU runs on
  shared machines, where to get tutorial cases without OpenFOAM, and
  `vela foamListRegions`. The packages install only `vela`, not the `vela*`
  entry points (README).
- Messages no longer say "GPU" in CPU builds (`vela -help`, decomposed-case
  notices), and an unknown function object type now names the closest
  implemented types instead of listing all of them.
