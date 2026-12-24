- OpenFOAM 13 `compressibleMultiphaseVoF` cases (damBreak4phaseLaminar) run
  with the module's own forms: `phaseProperties` with
  `physicalProperties.<phase>`, the mixture density formed from the phases
  after the alpha, temperature and pressure steps, the continuity error in
  the momentum and temperature equations, and `vDot.<phase>` fields. Gate
  `foundationCompressibleMultiphaseVoF`.
