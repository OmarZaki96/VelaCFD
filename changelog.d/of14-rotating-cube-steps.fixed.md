- OpenFOAM 14 cases without an OpenFOAM install: VelaCFD's own
  `caseDicts/setConstraintTypes` gives the coupled constraint types no
  `value`, as OpenFOAM 14 does, so a field-function internal field no
  longer breaks a nonConformalCyclic patch (rotatingCube).
- decomposePar on a binary case wrote a variableHeightFlowRate (or
  overset) patch without a value as broken text.
