- OpenFOAM 13 incompressibleVoF cases now follow OpenFOAM 13's alpha step
  (MULES and interfaceCompression, previously approximated by v1912's
  compression), its first-step old density and its once-per-step
  Crank-Nicolson ddt0 update. Cases that start with a moving interface
  were up to 50% off in U after one step; parshallFlume now matches
  OpenFOAM 13.
