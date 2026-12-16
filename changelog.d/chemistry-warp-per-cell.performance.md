- Warp-per-cell chemistry on the GPU: each cell's ODE integration (reaction
  rates, Jacobian, LU factorisation and solves) is spread over the 32 lanes of
  a warp, with results identical to the one-thread-per-cell integrator. It is
  on by default for mechanisms of 10 or more species
  (`VELA_CHEM_WARP_MIN_SPECIES`); `VELA_CHEM_WARP=0|1` forces it off or on.
  A100, counterFlowFlame2D: GRI-Mech (53 species) 86 -> 43 ms per step, a
  36-species mechanism 51 -> 29, a 10-species hydrogen one 9.8 -> 9.2.
  `VELA_CHEM_WARP=2` also spreads the back substitutions (about 5% faster,
  round-off differences).
