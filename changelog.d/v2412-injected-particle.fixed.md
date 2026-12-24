- OpenFOAM v2412 `injectedParticleInjection` and `injectedParticleDistributionInjection`
  take a particle's volume as pi/6 d^3, as v2412 does (v1912 cases keep pi/16), so the
  injected mass and parcel masses of the v2412 vofToLagrangian tutorials match.
- An injectedParticle cloud in the `positions` form whose cells are -1 (as
  extractEulerianParticles writes it) is now located by searching the mesh instead of
  being refused.
