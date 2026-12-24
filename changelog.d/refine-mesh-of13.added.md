- `vela refineMesh` reads OpenFOAM 13 cases: `set`, `zone` and `zones`
  selections (zone generators refined in sequence), per-zone `coordinates`
  with `e1`/`e2`/`e3` or `fieldBased`, overwrite by default with
  `-noOverwrite`, and OpenFOAM 13's log, geometry and zone mapping. Gated
  by `refineMesh13`; the OpenFOAM 13 throttle, wave, wave3D,
  floatingObjectWaves and DTCHull refinements match exactly.
