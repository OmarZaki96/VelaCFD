- Decomposed v2412/v2606 pimpleFoam runs with adaptive refinement and a
  `backward` or `CrankNicolson` ddt(U) went silently off OpenFOAM (p 3e-2,
  U 1e-3) from the first step that coarsened cells next to a processor
  boundary. The rebuilt solver's mapped old levels (the old-old level and
  the Crank-Nicolson flux-correction field) now keep the mapped processor
  values, as OpenFOAM's do. Crank-Nicolson `ddt0(...)` and
  `ddtCorrDdt0(U)` files of decomposed runs now hold the cells across on
  processor faces, as OpenFOAM writes them.
