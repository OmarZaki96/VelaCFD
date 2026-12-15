- OpenFOAM Foundation `multicomponentFluid` cases run as rhoReactingFoam or rhoReactingBuoyantFoam when
  they use heRhoThermo; `multicomponentMixture` with `defaultSpecie`, `const`/`eConst`/`Boussinesq` with
  internal energy, and steady `fluid` cases with `div(phi,K)` and `div(phi,(p|rho))` are read.
- `Gauss multivariateIndependent { ... }` for `div(phi,Yi_h)` (each specie with its own scheme), as v1912.
- OpenFOAM Foundation radiation settings: short absorption/scatter model names (`constant` with
  `constantCoeffs`, ...) and the wall emissivity given in the `G`/`IDefault` conditions
  (`emissivityMode lookup`); a `libs` list in `system/functions`.
