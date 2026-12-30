- The ISAT chemistry table of v1912 and v2412 TDAC cases takes the same
  decision as OpenFOAM's in every cell (add, grow or retrieve). It was an
  approximate table whose results agreed only to about the tolerance.
- v2412 reacting cases limit the equilibrium constants of reversible
  reactions as v2412 does (at VSMALL, not v1912's 1e-6). HO2 in DLR_A_LTS was
  up to 23% off.
- OpenFOAM 13 and 14 `absorptionEmissionModel greyMean` ignores `EhrrCoeff`,
  which only greyMeanCombustion and greyMeanReaction use.
