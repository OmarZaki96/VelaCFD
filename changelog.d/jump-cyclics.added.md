- Jump cyclics on scalar fields: `fixedJump`, `uniformJump`, `fan` and
  `porousBafflePressure` (previously a cyclic with these types silently ran
  as a plain cyclic), and the `fanPressure` inlet. Validated against
  OpenFOAM v1912 on TJunctionFan (pimpleFoam) and damBreakPorousBaffle
  (interFoam).
