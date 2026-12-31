- OpenFOAM 13/14 dynamicMeshDict entries that only a `#calc` or `$`
  expansion of the same file reads (a floating body's `rho` in `mass #calc
  "$rho*cmptProduct($<vector>L)"`) are no longer reported unread when the
  mover is read again in its translated form: `-strict` runs OpenFOAM 14's
  floatingObjectWaves.
