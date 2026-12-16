- Particle clouds on the GPU copy one status word per parcel move instead of
  the parcels' patch-fate and removal arrays (DPM/MPPIC collision sub-cycles
  move the parcels dozens of times per time step).
