- OpenFOAM 13 multiphaseEuler cases run decomposed on OpenFOAM 13's own
  multiphaseEuler path (processor patches; cyclic and AMI couples still take
  the v1912 path), including `multiphaseCoupledTemperature` walls between a
  multiphaseEuler fluid region and a solid whose faces sit on other
  processors. The decomposed multiRegion/CHT/wallBoiling tutorial matches
  OpenFOAM 13's 4-processor run to 1e-11 with tight solvers, and the gate
  `foundationEulerRegion` gained a 2-processor case with the fluid and the
  solid split differently.
