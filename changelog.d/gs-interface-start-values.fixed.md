- Natural-order `GaussSeidel`/`symGaussSeidel` smoothing (the CPU default
  below 25k cells, or `VELA_NATURAL_DIC=1`) now takes the neighbour values
  across cyclic, AMI and processor patches from the start of each sweep, as
  OpenFOAM does, and fills processor halos once per symmetric sweep. Before,
  it used values already updated in the same sweep, so it could converge in
  fewer sweeps than OpenFOAM and stop at a different solution. On v2412
  decayIsoTurb the first U solve now matches v2412 exactly (2 sweeps, final
  residual 7.81e-8); before, Vela stopped after 1 sweep at 5.2e-6.
