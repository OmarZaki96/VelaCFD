- Restarts of burning cases now match OpenFOAM: the coupled temperature walls
  of a wall fire, the mass totals of OpenFOAM 13 and 14 clouds, and PDRFoam
  cases whose mesh and obstacle fields are in an earlier time directory
  (these stopped with an error).
- OpenFOAM 13 and 14 fires restarted from a time with `p_rgh`, but without
  `0/p_rgh`, ran without buoyancy.
- The written heat release `Qdot` has OpenFOAM's values on walls, and
  OpenFOAM 13 and 14 `fvDOM` cases write `qem` and `a`.
