- The `energySpectrum` function object runs in decomposed cases as OpenFOAM
  v2412 does (every processor's cells scattered to their IJK slots on the
  master, the extents global), and logs v2412's "Mesh extents" and
  "Number of cells" lines. v2412's decayIsoTurb Allrun runs with only Vela.
