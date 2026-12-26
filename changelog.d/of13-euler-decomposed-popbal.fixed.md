- OpenFOAM 13 multiphaseEuler population balances now run decomposed.
  Before, Vela refused them, and lifting that refusal overran a buffer
  because wall faces were taken from the undecomposed patch numbering. The
  4-processor bubblePipe tutorial is as close to OpenFOAM 13's 4-processor
  run as the serial runs are to each other. The gate `of13EulerTitania`
  gained a 2-processor run.
