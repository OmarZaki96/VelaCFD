- OpenFOAM 13 and 14 cases: realizableKE and Spalart-Allmaras now use those
  versions' SMALL (DBL_EPSILON, not v1912's 1e-15) in their strain and
  vorticity clips. Where the strain is weak, as at the outlet of OpenFOAM 14's
  oscillatingInlet tutorial, nut differed from OpenFOAM by 1.5e-8; it now
  matches to round-off. New gate of14OscillatingInlet.
