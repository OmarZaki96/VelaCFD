- OpenFOAM Foundation `multicomponentFluid` cases run as rhoReactingFoam or rhoReactingBuoyantFoam when
  they use heRhoThermo; `multicomponentMixture` with `defaultSpecie`, `const`/`eConst`/`Boussinesq` with
  internal energy, and steady `fluid` cases with `div(phi,K)` and `div(phi,(p|rho))` are read.
- `Gauss multivariateIndependent { ... }` for `div(phi,Yi_h)` (each specie with its own scheme), as v1912.
