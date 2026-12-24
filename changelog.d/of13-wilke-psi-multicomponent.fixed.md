- OpenFOAM 13 multicomponentFluid cases with `hePsiThermo` use the fluid
  module's pressure corrector (they were far off with v1912 reactingFoam's),
  and `coefficientWilkeMulticomponentMixture` is supported
  (counterFlowFlame2D_GRI_TDAC now matches OpenFOAM 13).
