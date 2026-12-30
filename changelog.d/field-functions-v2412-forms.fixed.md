- `Lambda2` in OpenFOAM v2412 and later cases is the middle eigenvalue of
  symm(S&S + W&W) (v1912 and OpenFOAM 13: minus it), with v2412's
  symmTensor eigenvalues; `flowType` adds SMALL to the denominator and sums
  the magnitudes in OpenFOAM's order, as every version does; the cyclic and
  cyclicAMI patch values of `enstrophy`, `mag`, `magSqr`, `add`, `subtract`,
  `Lambda2`, `flowType` and the other field operations are evaluated again
  from their cell values in v2412 cases, as v2306+ do.
