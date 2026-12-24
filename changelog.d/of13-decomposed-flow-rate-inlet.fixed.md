- A decomposed run with a `flowRateInletVelocity` `meanVelocity` (or
  profiled) inlet no longer hangs when some processors hold none of the
  inlet's faces: every processor now joins the inlet's global sums
  (OpenFOAM 13 `multiRegion/CHT/coolingSphere` on 4 processors).
- `vela decomposePar` and `reconstructPar` on OpenFOAM 13 cases keep a
  `flowRateInletVelocity` inlet's `meanVelocity`, `profile` and `alpha`
  entries and write them as OpenFOAM 13 does (they were dropped, so the
  decomposed case lost its flow rate).
