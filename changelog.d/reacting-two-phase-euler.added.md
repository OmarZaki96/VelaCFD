- `reactingTwoPhaseEulerFoam` cases (`basicTwoPhaseSystem`, pure laminar
  phases): the Euler-Euler two-phase solver runs OpenFOAM v1912
  reactingEulerFoam's algorithm (blending by the continuous fractions, drag
  and virtual mass in the momentum matrices before relaxation, the drag
  recomputed for the pressure correctors, the energy equation's kinetic
  energy and pressure work), with SchillerNaumann and segregated drag,
  constantCoefficient virtual mass and RanzMarshall heat transfer, linear
  or no blending, constant or isothermal diameters. Validated against
  OpenFOAM v1912 on the laminar bubbleColumn tutorial (~1e-8 over 0.1 s) in
  `tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh`.
