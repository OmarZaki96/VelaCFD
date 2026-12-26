- In OpenFOAM 13 and 14 cases, `#calc` gets each `$variable` with all of
  its digits, as OpenFOAM does. Before, it got them at the write precision,
  so pipeCyclic's mesh (`halfAngle 45 [deg]`) was off by 1e-8.
- refineMesh across a rotational cyclic uses the patch's stated rotation
  and OpenFOAM's default match tolerance.
