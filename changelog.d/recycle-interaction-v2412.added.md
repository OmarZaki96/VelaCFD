- Lagrangian clouds read OpenFOAM v2412's `multiInteraction` patch
  interaction model with `standardWallInteraction` and
  `recycleInteraction` sub-models (the recycleParticles tutorial's
  setup): parcels leaving through a recycle outlet come back at a random
  point of its inlet patch with `nParticle` scaled by `recycleFraction`,
  with v2412's log report and restart counters. Validated against v2412
  by the `recycleInteractionV2412` gate.
