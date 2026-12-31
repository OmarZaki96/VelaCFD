- OpenFOAM 13/14 relaxation factors. Steady runs take `<name>Final`, which
  `default` or a pattern such as `".*"` also matches, before `<name>`, as
  OpenFOAM does (`U 0.9; ".*" 0.7;` relaxes U by 0.7). Transient runs take the
  `pFinal`, `p_rghFinal` and `rhoFinal` factors in the last pressure corrector
  of every outer corrector and `p`, `p_rgh` and `rho` in the others; they took
  the Final ones throughout the last outer corrector.
