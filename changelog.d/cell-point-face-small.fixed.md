- v1912/v2412 cases: cellPointFace sampling used OpenFOAM 13's SMALL (the
  machine epsilon) where v1912/v2412 use 1e-15, so a sample a few 1e-16 m
  outside a tet (on a cell edge, for example) could take weights that sum to
  1.5 and report 1.5 times the value. OpenFOAM 13/14 point searches now also
  use their own SMALL.
