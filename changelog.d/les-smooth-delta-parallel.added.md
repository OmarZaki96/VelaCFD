- The `smooth` LES delta now works in decomposed runs: its face-cell wave
  crosses the processor patches as OpenFOAM's FaceCellWave does (v1912 and
  v2412 decomposed throttle runs agree to round-off). Gate
  `cavitating` case throttleLESPar.
