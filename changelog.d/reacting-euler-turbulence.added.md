- reactingTwoPhaseEulerFoam cases: phase turbulence with the RAS `kEpsilon`
  and `mixtureKEpsilon` and the LES `Smagorinsky`, `SmagorinskyZhang`,
  `continuousGasKEqn` and `NicenoKEqn` models, with the turbulent thermal
  diffusivity `alphat` (`compressible::alphatWallFunction` walls) in the
  phase energy equations, validated against OpenFOAM v1912 on the RAS and
  LES bubbleColumn tutorials.
- reactingTwoPhaseEulerFoam cases: turbulent dispersion (`constantCoefficient`,
  `LopezDeBertodano`, `Burns`, `Gosman`), with v1912's pair orientation.
