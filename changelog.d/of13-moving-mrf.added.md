- OpenFOAM 13 moving meshes with non-conformal couples now accept MRF zones
  away from the couple in `incompressibleFluid`, `incompressibleVoF` and
  `multiphaseEuler` (the zone's boundary faces follow each re-stitch, and
  `multiphaseEuler`'s correctPhi fluxes are made relative in the frame).
  A zone with cells on the couple is refused by name: OpenFOAM 13 keeps that
  zone's couple faces from the start, as moving the couple is not a topology
  change for its MRF. MRF on moving couples stays refused in `fluid`.
