- Opt-in warp-per-cell chemistry on the GPU (`VELA_CHEM_WARP=1`): each cell's
  ODE integration (reaction rates, Jacobian, LU factorisation and solves) is
  spread over the 32 lanes of a warp, with results identical to the default
  integrator. It is for large mechanisms whose cells all cost about the same:
  the GRI-Mech counterFlowFlame2D runs at 47 ms per step instead of 90 on an
  A100, while small mechanisms (aachenBomb) are slower with it.
  `VELA_CHEM_WARP=2` also spreads the back substitutions (about 5% faster,
  round-off differences).
