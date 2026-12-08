# Electromagnetics: electrostaticFoam, mhdFoam

## electrostaticFoam

`vela` runs a case whose `application` is `electrostaticFoam` with the
solver of OpenFOAM v1912: the electric potential `phi` and the space-charge
density `rho` of a charged-particle drift, as in the chargedWire tutorial.
Each time step solves

```
laplacian(phi) + rho/epsilon0 = 0
rhoFlux = -k |Sf| snGrad(phi)
ddt(rho) + div(rhoFlux, rho) = 0
```

`constant/physicalProperties` gives the permittivity `epsilon0` and the
charge mobility `k` (as `name [dimensions] value` or plain values). The
fields `phi` (a volScalarField, not a flux) and `rho` are read from the start
time and written at each write time; `rhoFlux` is not written, as in v1912.
The schemes are looked up as `laplacian(phi)`, `snGrad(phi)` and
`div(rhoFlux,rho)`, and the solvers as `phi` and `rho`. Each step's log line
is `Iteration = <time>`.

Validation (`tests/electromagnetics/em_validation.sh`): the chargedWire
tutorial, with `phi` and `rho` solved to 1e-14, matches v1912 to about
1e-11 over the tutorial's 400 steps (gate 1e-9). With the tutorial's own
linear solvers (relTol 0.2, symGaussSeidel) the transient depends on the
solvers, and the steady state at t = 0.02 agrees to 3e-6 (gate 1e-4). Each
comparison has a must-fail control (`k`, or `epsilon0` at steady state,
changed by 0.1%), and a determinism gate requires identical bytes from two
runs.

## mhdFoam

`vela` runs a case whose `application` is `mhdFoam` with the solver of
OpenFOAM v1912: incompressible laminar flow of a conducting fluid in a
magnetic field `B`, as in the hartmann tutorial. Each time step is the
icoFoam PISO step with the Lorentz force in the momentum equation,

```
ddt(U) + div(phi,U) - div(phiB, 2 DBU B) - laplacian(nu,U) + grad(DBU |B|^2) = -grad(p)
```

followed by the `BPISO` loop (`nCorrectors`, default 1, and
`nNonOrthogonalCorrectors`, default 0) for the induction equation and the
magnetic flux pressure `pB` that keeps `div(B) = 0`:

```
ddt(B) + div(phi,B) - div(phiB,U) - laplacian(DB,B) = 0
laplacian(1/A_B, pB) = div(phiB),   phiB -= pBEqn.flux()
```

with `DB = 1/(mu sigma)` and `DBU = 1/(2 mu rho)`. `constant/transportProperties`
gives `rho`, `nu`, `mu` and `sigma`. `p`, `U`, `pB` and `B` are read from the
start time (`phiB` too when present, otherwise it is the flux of `B`), and
`pB`, `B` and `phiB` are written with the icoFoam fields. The schemes are
looked up as `div(phiB,((2*DBU)*B))`, `div(phi,B)`, `div(phiB,U)`,
`laplacian(DB,B)` and `laplacian(rABf,pB)`, and the solvers as `B`, `pB` and
`pBFinal` (the last corrector). Each `BPISO` corrector logs the
volume-weighted magnetic flux divergence error.

Validation (`tests/electromagnetics/em_validation.sh`): the hartmann
tutorial with every equation solved to 1e-14 matches v1912 to about 1e-11
(`pB`) and 1e-13 (`U`, `B`, `p`) over 20 steps (gate 1e-9). With the
tutorial's own solvers, `U`, `p` and `B` agree to about 1e-5 over its 400
steps (gate 1e-4); `pB` there carries the linear-solver tolerance (5e-4
relative) and is compared in the tight case only. Both comparisons have a
must-fail control (`sigma` changed by 0.1%).
