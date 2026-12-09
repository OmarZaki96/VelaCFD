- Compressible solvers no longer write `dpdt` (nor read it on restart) on a
  static mesh; OpenFOAM v1912 does so only on dynamic meshes, and a restart
  from a written `dpdt` started the energy equation with a different dp/dt.
