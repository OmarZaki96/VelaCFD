- OpenFOAM 13 and 14 reacting cases with local time stepping, restarted from a
  later time, no longer take a heat-release time scale from the Qdot written
  there on the first step. OpenFOAM computes Qdot from the reaction rates, which
  are zero until the first reaction solve; VelaCFD's first local time steps
  were up to 9 times smaller (counterFlowFlame2DLTS restarted at 200: U 0.3 off,
  now 2e-9).
