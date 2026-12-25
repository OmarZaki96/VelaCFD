- OpenFOAM 13 cases: the model wall distance (`wallDist` meshWave) leaves
  out wall faces that non-conformal couples cover to below `minFaceFraction`
  (default 0.1) of their area, as OpenFOAM 13 does.
- OpenFOAM 13 cases: the `yPlus` function object uses the turbulence model's
  near-wall distance, which follows moving and restitched meshes (it used a
  distance computed once from the unstitched mesh, 2.5 times too large on
  covered wall faces of ballValve).
