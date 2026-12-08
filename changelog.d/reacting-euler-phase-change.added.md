- reactingTwoPhaseEulerFoam cases: thermal phase change
  (`thermalPhaseChangeTwoPhaseSystem`): two-resistance heat transfer
  (`heatTransfer.<phase>` tables with `RanzMarshall`, `spherical` and
  `constantNu`), `constant` and `Antoine` saturation models, and the
  interfacial mass transfer `iDmdt` in the energy, momentum and pressure
  equations, validated against OpenFOAM v1912 on a steamInjection variant.
- reactingTwoPhaseEulerFoam cases: `sensibleEnthalpy` phases with `dpdt`,
  and the `hRefConst` and `eRefConst` thermodynamics.
