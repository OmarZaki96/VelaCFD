- `vela topoSet` prints OpenFOAM's whole log (Create time, Create polyMesh,
  Reading the dictionary, End), names the start time when the case has no
  time directory, prints the regionToCell/regionsToCell region lines in
  v1912 too, and orders setsToFaceZone orientation warnings as OpenFOAM
  does. Meshes with cyclicACMI patches are refused in v2412 (its mesh read
  logs the ACMI coverage).
