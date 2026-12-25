- OpenFOAM v2412 cases: `movingWallVelocity` takes the old face centres
  as OpenFOAM's `face::centre` of the old points, so a wall at rest gets
  OpenFOAM's round-off wall velocity; on an open atmosphere that round-off
  decides inflow or outflow in the first step (floatingObject). v1912 does
  the same but stays on the mesh face centres for now (see
  docs/openfoam-versions.md).
