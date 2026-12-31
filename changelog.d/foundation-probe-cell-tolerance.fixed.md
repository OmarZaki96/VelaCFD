- OpenFOAM 13/14 cases: a probe or sample point that lies a hair (more than
  about 1e-15 m) past a cell face is now taken in the cell it is in, as
  OpenFOAM 13/14 do; Vela used a 1e-12 m tolerance there and could report the
  cell behind it (up to 21% off in U on damBreak).
