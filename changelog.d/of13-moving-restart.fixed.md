- OpenFOAM 13/14 VoF restarts of a moving mesh now keep the velocity read on
  moving walls (a floating body's wall) and the flux read on walls that fix
  U, as OpenFOAM 13/14 do: they mark the mesh as moving only at its first
  motion, so the start-up correctUphiBCs changes nothing. Before, VelaCFD
  applied v2412's start-up wall velocity, and a restarted floatingObject was
  about 1e-6 off OpenFOAM 13's restart from the first step (since 0.7.0).
- OpenFOAM 13 rigidBodyMotion with one body: on a restart, points of zero
  weight keep the displacement read from pointDisplacement instead of going
  back to points0 (points that the refiner added while they moved).
- A restart from a mesh whose topology changed (`<time>/polyMesh`) with an
  OpenFOAM 13/14 mover and no `<time>/points0` is now refused by name, as
  OpenFOAM stops, instead of moving the mesh from the wrong initial points.
- A decomposed restart of a refining mesh whose processor directories have
  no `constant/polyMesh` (decomposed from a refined time alone) is now
  refused with a message saying what to do, instead of stopping on a
  missing file.
