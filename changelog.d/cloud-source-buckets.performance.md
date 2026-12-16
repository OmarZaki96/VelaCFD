- Particle clouds sort their per-cell momentum, energy, mass and void-fraction
  sources with one GPU thread per parcel instead of one per source slot
  (32 per parcel), for every move sub-cycle.
