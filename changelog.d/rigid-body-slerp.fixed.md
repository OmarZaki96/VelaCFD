- VoF solvers keep the momentum transport's mixture viscosity current after
  every alpha solve, so the viscous force on a moving body between outer
  correctors matches OpenFOAM (gate `of13FloatingBody`).
