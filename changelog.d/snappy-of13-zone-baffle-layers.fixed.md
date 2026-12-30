- snappyHexMesh (OpenFOAM 13/14): layers next to an internal faceZone now
  match OpenFOAM 13. The layer shrinker took the zone's baffle pairs in the
  wrong orientation, so after a zero error reduction it grew the bad region
  from the wrong cell and moved other points. The printed layer thickness
  after the baffles are merged back, and the `wrongFaces` set format, also
  follow OpenFOAM 13 now.
