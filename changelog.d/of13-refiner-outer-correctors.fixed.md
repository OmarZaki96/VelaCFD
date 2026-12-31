- OpenFOAM 13 refiner cases with `moveMeshOuterCorrectors yes`: the flux
  after a refinement is rebuilt from `Uf` and corrected again in every
  outer corrector, as OpenFOAM 13 does (v1912 and v2412 cases still
  correct it once).
- OpenFOAM 13 `noSlip` on a moving mesh follows the mesh's motion normal
  to the wall (`U = n meshPhi/|Sf|`). Before, it was held at zero. A coarse
  `floatingObject`, whose mover reaches the tank walls, now matches
  OpenFOAM 13 to 5e-8 over 20 steps, with 21 refinements and unrefinements
  (it was 7e-4 after the first one).
