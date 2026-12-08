- Case files: `$....name` (three or more levels up, as in the
  TJunctionArrheniusBirdCarreauTransport tutorial) now resolves like
  OpenFOAM, and a dictionary variable inside a list of dictionaries
  (`( plane1 { ${_plane} ... } )`, squareBend's sampling) expands to its
  entries instead of failing.
