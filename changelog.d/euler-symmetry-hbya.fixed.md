- Euler solvers (twoPhaseEulerFoam, multiphaseEulerFoam, reactingTwoPhaseEulerFoam,
  reactingMultiphaseEulerFoam; pU and faceMomentum): the H/HbyA face values on
  symmetry and symmetryPlane patches are now mirrored as in OpenFOAM, so no flux
  passes through them (they used the cell values). Ported from the
  chtMultiRegionTwoPhaseEulerFoam work; new gates bubbleColumnSymmetry(Face).
