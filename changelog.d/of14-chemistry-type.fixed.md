- OpenFOAM 14 cases whose `chemistryProperties` still has OpenFOAM 13's `chemistryType` use the ODE solver
  of the `ode` dictionary, as OpenFOAM 14 does. An `EulerImplicit` left there was used without a message.
