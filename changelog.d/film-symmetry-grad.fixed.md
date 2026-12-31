- OpenFOAM 13/14 film (isothermalFilm/film modules): on symmetry planes the
  velocity gradient now starts from the patch's transformed value, as
  OpenFOAM's gradient fields take the constraint patch's type, before its
  normal component is set. Film cases with symmetry sides drifted 1e-7 per
  step (splashPanel restarted at 0.4 s: 1e-7 -> 5e-15 off; a sideways
  drifting film 5e-6 off after 0.04 s).
