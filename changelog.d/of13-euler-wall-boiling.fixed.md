- OpenFOAM 13 multiphaseEuler: `Gauss linearUpwind <grad>` now uses the
  named gradient scheme for U, h, K, p/rho and the species (it used
  `grad(<field>)`); the same fix applies to the phase momentum equations
  of the v1912/v2412 Euler solvers.
- OpenFOAM 13 multiphaseEuler: phase change now enters the phases' k and
  omega/epsilon equations (the other phase's value for the incoming
  mass), alphat is updated only before the energy equations (the written
  alphat lags nut as in OpenFOAM 13), and every phase keeps Cp and kappa
  from its last thermo update.
- Mapped patches: a sample point that lies exactly on a face between two
  cells now picks the lower cell index, as OpenFOAM does.
