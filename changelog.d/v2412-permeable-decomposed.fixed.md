- Decomposed runs with v2412's phase-permeable wall conditions
  (damBreakPermeable): prghPermeableAlphaTotalPressure reads p as the
  PatchFunction1 it is ("constant 0", as decomposePar writes it), and both
  conditions accept the mixed coefficients decomposePar writes (unread, as
  in v2412) under -strict. Gate `permeableV2412` decomposed case.
