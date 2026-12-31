- reactingTwoPhaseEulerFoam/reactingMultiphaseEulerFoam (v1912, v2412,
  v2606): a population balance restart now checks that the size groups add
  to one after `renormalizeAtRestart`/`renormalize` and on the boundary faces
  too, as OpenFOAM does. A restart from a developed run whose outlet has
  backflow faces (every group 0 there) stops with OpenFOAM's message instead
  of running a case OpenFOAM refuses.
