- `multiphaseEulerFoam` cases (OpenFOAM v1912's N-phase incompressible
  Euler-Euler solver): any number of phases, each with its own velocity,
  explicit MULES with interface compression and limitSum, drag
  (SchillerNaumann, Ergun, Gibilaro, GidaspowErgunWenYu,
  GidaspowSchillerNaumann, SyamlalOBrien, WenYu, interface, blended),
  virtual mass, surface tension with contact angles, MRF zones; laminar
  phases. Validated against OpenFOAM v1912 on the bubbleColumn,
  damBreak4phase and mixerVessel2D tutorials (~1e-8) in
  `tests/multiphase/multiphase_euler_openfoam_validation.sh`.
- `fluxCorrectedVelocity` boundary condition (the outlet velocity's normal
  component set from the flux).
- `twoPhaseEulerFoam` cases: two compressible phases, each with its own
  velocity and temperature, coupled by blended interfacial drag
  (SchillerNaumann, Ergun, WenYu, GidaspowErgunWenYu, segregated; linear
  or no blending), virtual mass (constantCoefficient),
  heat transfer (RanzMarshall), lift (constantCoefficient, Tomiyama), wall
  lubrication (Antal, Frank, Tomiyama) and turbulent dispersion
  (constantCoefficient, LopezDeBertodano, Burns, Gosman); explicit MULES for the fraction with the
  relative flux and compressibility source, the partial-elimination
  pressure corrector, constant, isothermal or IATE bubble diameters,
  laminar or turbulent phases (RAS `kEpsilon` per phase or
  `mixtureKEpsilon` for the pair; LES `Smagorinsky`, `SmagorinskyZhang`,
  `continuousGasKEqn` and `NicenoKEqn`), the `phasePressure` and
  `kineticTheory` particle phases with `implicitPhasePressure`, the `interstitialInletVelocity`
  inlet, MRF zones, and semi-implicit
  fvOptions sources of phase mass, momentum and energy. Validated against
  OpenFOAM v1912 on the laminar, RAS and LES bubbleColumn, the
  bubbleColumnIATE and the laminar and RAS fluidisedBed tutorials
  plus bubble columns with the lift, wall-lubrication and
  turbulent-dispersion models switched on (seventeen variants, ~1e-8, the
  laminar fluidised bed 1.5e-7 after 10 steps; the injection
  sources and an MRF zone in the L2 norm) in
  `tests/multiphase/two_phase_euler_openfoam_validation.sh`.
- Field files: `referenceLevel` is now applied (added to the internal and
  patch values, as OpenFOAM reads it) instead of being kept as an unused
  entry.
- fvOptions in an `options` sub-dictionary of `constant/fvOptions` (as the
  twoPhaseEulerFoam injection tutorial writes them) are now read.
- `prghPressure` boundary condition (`p_rgh` from a given `p` and the
  density at the face).
