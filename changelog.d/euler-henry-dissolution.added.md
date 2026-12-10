- reactingTwoPhaseEulerFoam cases: multi-component liquid phases
  (`multiComponentMixture` with const transport, hConst or eConst thermo
  and perfectFluid, rhoConst, incompressiblePerfectGas or perfectGas
  species) and the `Henry` interface composition for gas dissolving in a
  liquid. Validated against OpenFOAM v1912 on the
  bubbleColumnEvaporatingDissolving tutorial (~4e-9 over 20 steps).
