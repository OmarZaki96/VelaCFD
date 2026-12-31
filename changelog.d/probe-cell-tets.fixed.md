- Probes and other point lookups (probes, mapped internal values, stream
  line seeds) now find a point's cell with OpenFOAM's cell-tet test. On
  warped cells the old flat-face test could put a probe in the wrong cell, or
  in none at all, in which case the probe silently read -1e300.
