- `icoReactingMultiphaseInterFoam` runs OpenFOAM v2412 cases with v2412's
  rules: alpha sub-cycles around the whole phase-system solve, no continuity
  solve in the PIMPLE loop and the energy equation before the momentum
  equation, implicit latent heat, `includeVolChange`, the
  `kineticGasEvaporation` model and tabulated (`icoTabulated`,
  `hTabulated`, `tabulated`) thermo. It also runs on moving meshes and with
  more than one outer corrector. The v2412 mixerVesselAMI2D and
  solidMelting2D tutorials match OpenFOAM v2412 to 1e-10 (gate
  `icoReactingV2412`).
- Point interpolation in v2412 cases adds the contributions from across a
  cyclicAMI, as OpenFOAM v2412 does.
