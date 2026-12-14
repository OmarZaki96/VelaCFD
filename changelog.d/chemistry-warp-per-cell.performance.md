- Opt-in warp-per-cell chemistry on the GPU (`VELA_CHEM_WARP=1`): each cell's
  ODE integration (reaction rates, Jacobian, LU factorisation and solves) is
  spread over the 32 lanes of a warp. This is for large mechanisms whose cells
  all cost about the same (e.g. GRI-Mech). With `VELA_CHEM_WARP=2` the back
  substitutions stay on one lane, so the results are identical to the default
  integrator.
