- OpenFOAM 13 and 14 cases that restart with `backward` time stepping from files without old time levels
  (`U_0`, `k_0`, ...), for example after switching from Euler, take the first step as Euler for those fields,
  as OpenFOAM does. Vela took it as backward for incompressible flow, species and turbulence, and the first
  step was wrong by up to the size of the fields.
