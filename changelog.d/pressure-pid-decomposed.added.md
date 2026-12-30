- pressurePIDControlInletVelocity in decomposed runs (it was refused): the
  inlet flow rate, area and density and the two faceZones' areas, centres
  and pressures are summed over every processor, as OpenFOAM's gSum and
  reduce do. faceZones with faces on coupled patches are still refused.
