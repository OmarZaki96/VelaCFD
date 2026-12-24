- OpenFOAM 13 steady buoyant `fluid` cases: the density is updated from the
  thermo before the pressure equation, the net pressure-buoyancy force is
  relaxed instead of p_rgh, alphat is predicted at the start of each
  iteration, alphatJayatillekeWallFunction uses OpenFOAM 13's form (no heat
  flux term), and the density field is written, as OpenFOAM 13 does.
