- Finite-rate chemistry in `reactingFoam` cases: the laminar combustion
  model with (ir)reversible Arrhenius, third-body and Lindemann / Troe
  fall-off reactions (equilibrium constants from the janaf Gibbs energy),
  and the `EulerImplicit` and `ode` (seulex, Rosenbrock34) chemistry
  solvers, one GPU thread per cell; the reaction rates feed the species
  equations and `Qdot` the energy equation. Validated against OpenFOAM
  v1912 on counterFlowFlame2D to 0.1 s (flame forming, ~1e-9) and on the
  GRI-Mech 3.0 counterFlowFlame2D_GRI (53 species, ~1e-11).
- Turbulent combustion models `PaSR` and `EDC` (versions v1981 to v2016)
  for reactingFoam and rhoReactingFoam, validated against OpenFOAM v1912
  on counterFlowFlame2D with kEpsilon (~1e-9, kappa included).
- `rhoReactingFoam` cases: reactingFoam with `heRhoThermo` and
  rhoPimpleFoam's pressure corrector, validated against OpenFOAM v1912 on
  counterFlowFlame2D with chemistry to 0.1 s (~5e-9).
