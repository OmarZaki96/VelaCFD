- `laplacianFoam` (diffusion of `T` with `DT` from transportProperties or
  a `DT` field; writes `gradTx`, `gradTy`, `gradTz` and `flux`) and
  `financialFoam` (Black-Scholes, with its raw `V` and `delta` graphs),
  validated against OpenFOAM v1912 on the flange and europeanCall tutorials
  (fields agree to about 2e-10).
