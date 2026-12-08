# Electromagnetics: electrostaticFoam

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
