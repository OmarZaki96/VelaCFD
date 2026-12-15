- `vela createZones`: OpenFOAM 13's createZones (`system/createZonesDict`
  zone generators: box, sphere, cylinder, annulus, containsPoints, lookup,
  face, plane, point, union, difference, surface). Zone files are identical
  to OpenFOAM 13's for every generator (gate `createZones`) and for the
  createZones calls of 11 OpenFOAM 13 tutorials.
- Zone files in OpenFOAM 13's form (no `type`, face zones without a
  flipMap) are read.
- `vela createBaffles` runs OpenFOAM 13 dictionaries (`owner`/`neighbour`,
  `type surface`, `fields`, `.orig` fields, OpenFOAM 13 cyclic ordering and
  zone mapping); the mesh matches OpenFOAM 13's on the filter tutorial.
- Named dimension sets of OpenFOAM 13 (`[velocity]`, `[pressure]`, ...)
  are read.
