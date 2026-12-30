- OpenFOAM 13 and 14 fires with `semiImplicit yes` or the `diffusion` model gave
  wrong results. The heat release is now evaluated after the species, as in
  OpenFOAM. In a pool fire, `k` was up to 56% off after six steps with
  `semiImplicit yes`, and 2% with `diffusion`.
- OpenFOAM 13 and 14 fires without `hydrostaticInitialisation` now start from
  `p_rgh = p - rho gh - pRef`, as OpenFOAM does. The `p_rgh` file was used as it is.
- `active no` in `combustionProperties` no longer turns the combustion off in
  OpenFOAM 13 and 14 cases, which have no such entry and keep burning.
- OpenFOAM 14 cases that give a combustion model's coefficients both in `<model>` and
  in `<model>Coeffs` now use `<model>`, as OpenFOAM does.
