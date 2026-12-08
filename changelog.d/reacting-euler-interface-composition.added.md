- reactingTwoPhaseEulerFoam cases: multi-component gas phases
  (`multiComponentPhaseModel`, sutherland/janaf/perfectGas species) with
  their mass fraction equations, and interface-composition phase change
  (`interfaceCompositionPhaseChangeTwoPhaseSystem`): the `saturated`
  composition with `ArdenBuck`, `Antoine`, `AntoineExtended` and `constant`
  vapour pressures, `spherical` and `Frossling` mass transfer and the
  Newton-corrected interface temperature, validated against OpenFOAM v1912
  on bubbleColumnEvaporating variants.
