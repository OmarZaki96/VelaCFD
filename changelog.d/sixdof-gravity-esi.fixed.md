- ESI OpenFOAM v2006 to v2406 cases: `sixDoFRigidBodyDisplacement` takes `g`
  from `constant/g` when the condition gives none, as these releases do.
  Before, Vela applied this only from v2412, so a body in a v2006-v2212
  case fell without gravity (sphereDrop on v2212 was 0.26 off in U).
