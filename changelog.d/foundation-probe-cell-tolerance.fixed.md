- OpenFOAM 13/14 cases: a probe or sample point that lies a hair past a cell
  face (more than OpenFOAM 13/14's tolerance, the machine epsilon) is now
  taken in the cell it is in, as OpenFOAM 13/14 do; Vela used a 1e-12 m
  tolerance there and could report the cell behind it (up to 21% off in U on
  damBreak).
