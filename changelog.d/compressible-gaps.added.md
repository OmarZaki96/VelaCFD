- sonicFoam cases (`velaSonic`, or `vela` with `application sonicFoam`):
  transient trans-sonic and supersonic gas flow with the transonic
  pressure equation, laminar and turbulent. Validated against OpenFOAM
  v1912 on the shockTube, forwardStep and prism tutorials (new gate
  `tests/compressible/sonic_validation.sh`).
- rhoPorousSimpleFoam cases (`velaRhoPorousSimple`, or `vela` with
  `application rhoPorousSimpleFoam`): porosity zones from
  `constant/porosityProperties`, pressure-explicit and pressure-implicit
  (tensorial rAU, tensor-diffusivity pressure Laplacian). Validated against
  OpenFOAM v1912 on the angledDuct tutorials (new gate
  `tests/compressible/porous_validation.sh`).
- `supersonicFreestream` velocity condition (Prandtl-Meyer turning of a
  supersonic far field).
- rhoCentralFoam local time stepping (`localEuler`, rDeltaT from the
  central-scheme wave speeds with `maxCo`, `maxDeltaT` and
  `rDeltaTSmoothingCoeff`) and JANAF thermodynamics (`thermo janaf`,
  validated with rhoCentralFoam).
- `maxwellSlipU`, `smoluchowskiJumpT` (rarefied-gas walls) and
  `partialSlip` (vectors) boundary conditions.
- Validated against OpenFOAM v1912 with new rhoCentralFoam gates:
  LadenburgJetLTS, forwardStepLTS (JANAF) and forwardStepRarefied.
- `advective` and `waveTransmissive` (non-reflecting outflow, with the
  field's ddt scheme and optional relaxation towards `fieldInf` over
  `lInf`) and `totalTemperature` boundary conditions. Validated against
  OpenFOAM v1912 on the LadenburgJet60psi rhoCentralFoam tutorial (at
  write precision) and the full sineWaveDamping rhoPimpleFoam tutorial,
  both new validation gates.
- fieldAverage means are visible to fvOptions (`URef UMean` of
  `acousticDampingSource`, as in the sineWaveDamping tutorial).
