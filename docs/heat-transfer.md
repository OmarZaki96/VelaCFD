# Buoyant flow with heat transfer

`vela` runs a case whose `system/controlDict` names
`application buoyantBoussinesqSimpleFoam;` (steady, SIMPLE) or
`application buoyantBoussinesqPimpleFoam;` (transient, PIMPLE) with
VelaCFD's Boussinesq solvers (`src/solvers/boussinesq.cpp`). They cover
buoyancy-driven, incompressible flow with heat transfer on a static mesh,
as OpenFOAM v1912's solvers of the same names do. The algorithm follows
OpenFOAM's published one; no OpenFOAM code is copied.

`application buoyantSimpleFoam;` and `application buoyantPimpleFoam;` run
the compressible buoyant solvers (`src/solvers/buoyant.cpp`); see
[below](#the-compressible-buoyant-solvers).

## What the Boussinesq solvers solve

- **Density**: the kinematic density `rhok = 1 - beta (T - TRef)` drives
  the buoyancy. `beta`, `TRef`, the laminar Prandtl number `Pr` and the
  turbulent one `Prt` are read from `constant/transportProperties`,
  besides `transportModel Newtonian` and `nu`.
- **Pressure**: the solved pressure is `p_rgh = p - rhok g.h` (kinematic,
  m^2/s^2). `g` comes from `constant/g`, the optional reference height from
  `constant/hRef`. `p = p_rgh + rhok g.h` is written; when `p_rgh` has no
  fixed level, `p` is shifted to `pRefValue` at `pRefCell` and `p_rgh`
  follows.
- **Momentum**: as `simpleFoam` / `pimpleFoam`, solved (when
  `momentumPredictor` is on) against
  `reconstruct((-ghf snGrad(rhok) - snGrad(p_rgh)) |Sf|)`.
- **Temperature**: `ddt(T) + div(phi, T) - laplacian(alphaEff, T) ==
  fvOptions(T)` with `alphaEff = nu/Pr + alphat` and `alphat = nut/Prt`,
  relaxed with the `T` equation factor, solved after the momentum predictor
  and before the pressure correction, as OpenFOAM does.
- **Pressure correction**: the buoyancy flux
  `phig = -rAUf ghf snGrad(rhok) |Sf|` joins `phiHbyA`; `fixedFluxPressure`
  walls take the gradient that matches it; after the solve
  `U = HbyA + rAU reconstruct((phig - flux)/rAUf)` with the flux of the
  relaxed `p_rgh`. The transient solver adds `rAUf ddtCorr(U, phi)` and,
  like OpenFOAM, does not call `adjustPhi`.
- **Turbulence**: every incompressible RAS and LES model VelaCFD has, on the
  laminar `nu` (no buoyancy production term, as in v1912's standard models).
- **alphat walls**: `alphatJayatillekeWallFunction` (thermal law of the
  wall, with the y+ of the `nut` wall function on the patch, or from the
  wall shear otherwise); `calculated` and fixed-value patches.

The p_rgh building blocks (gravity, `gh`/`ghf`, the momentum solve with the
face force and the p_rgh corrector) are shared with `interFoam` in
`src/solvers/p_rgh.cpp`, so the region solvers of multi-region cases can
reuse them.

## The compressible buoyant solvers

`buoyantSimpleFoam` (steady) and `buoyantPimpleFoam` (transient) are the
rho solvers of [compressible.md](compressible.md) (thermophysical models,
energy equation in h or e, continuity, RAS and LES turbulence with
`alphat` wall functions) solving for `p_rgh = p - rho g.h` (Pa):

- **Fields**: `p` is read as the thermodynamic pressure and written; `rho`
  always comes from the thermo (not read, not written), as in v1912.
  At start-up `p_rgh = p - rho gh`; the transient solver shifts `p` to
  `pRefValue` at `pRefCell` when `p_rgh` has no fixed level.
- **Momentum**: `ddt(rho, U) + div(phi, U) + divDevRhoReff(U)`, relaxed,
  solved (with `momentumPredictor`) against
  `reconstruct((-ghf snGrad(rho) - snGrad(p_rgh)) |Sf|)`.
- **Energy**: the rho solvers' equation with `rho (U.g)` on the right-hand
  side (the steady form with `div(phi, K)` or `div(phi, Ekp)`).
- **Pressure**: `phig = -rhorAUf ghf snGrad(rho) |Sf|`;
  `phiHbyA = flux(rho HbyA)` (+ `rhorAUf ddtCorr(rho, U, phi)` in the
  transient solver) + `phig`; `fixedFluxPressure` from the mass flux; then
  - steady: `laplacian(rhorAUf, p_rgh) == div(phiHbyA)` with `adjustPhi`;
    in a closed volume `p` takes its level from `pRefValue` (incompressible
    equation of state) or from the initial mass; `rho = thermo.rho()`
    relaxed with the `rho` field factor;
  - transient: `ddt(rho) + psi correction(ddt(p_rgh)) + div(phiHbyA) -
    laplacian(rhorAUf, p_rgh)`, `pressureControl` limits on `p`, the level
    from the initial mass when `p_rgh` has no fixed level, `correctRho`,
    the continuity equation and `dpdt`.
  - `U = HbyA + rAU reconstruct((phig -+ flux)/rhorAUf)` with the flux of
    the relaxed `p_rgh`.
- **Time schemes**: Euler and backward (Crank-Nicolson and local time
  stepping are refused for these solvers).

The building blocks (`BuoyantSolver::correctPressureBuoyant`,
`addEnergySource`, `pRghFromP`, and the rho solvers' momentum, energy,
continuity and turbulence steps) are public, so a fluid region of a
multi-region solver can drive them in its own order.

## Not supported yet

- Radiation (`constant/radiationProperties` with a model other than `none`
  is refused), so the radiation tutorials (hotRadiationRoom,
  thermocoupleTestCase, simpleCarSolarPanel) do not run.
- `lumpedMassWallTemperature` and `nutUWallFunction` boundary conditions.
- Non-Newtonian `transportModel`s in the Boussinesq solvers (refused).
- Fluid regions of multi-region (CHT) cases (solid regions run, see
  [multi-region.md](multi-region.md)) and baffles (circuitBoardCooling).

## Validation

`tests/heatTransfer/openfoam_validation.sh <build-dir>` runs OpenFOAM v1912
and `vela -strict` with tight linear-solver tolerances and compares U,
p_rgh, p, T, phi, and alphat, nut and k, epsilon or omega where the case has
them (gate: 1e-7 of the largest value for the Boussinesq solvers, 1e-6 for
the compressible ones). Each case has a must-fail control with nu (mu)
changed by 0.1%; determinism gates repeat hotRoomSimple and
hotRoomCompressible with binary output and check that one ULP of nu (mu)
changes the bytes.

The compressible solvers solve for p_rgh around 1e5 Pa, so a converged
pressure solve is only defined to ~1e-9 Pa (VelaCFD's DIC is a multicolour
variant, so its iterates differ from OpenFOAM's at that level), which moves
U by ~1e-8 per step; the h equation (h ~ 3e5 J/kg) amplifies flux
differences of the same size. Their cases therefore run a few steps, and
buoyantCavity starts from OpenFOAM's iteration 20: from rest, its first
fluxes are pure round-off.

| case | settings | max rel. difference |
|---|---|---|
| hotRoomSimple | buoyantBoussinesqSimpleFoam hotRoom, kEpsilon, Jayatilleke walls, 20 iterations | ~1e-12 |
| hotRoomPimple | buoyantBoussinesqPimpleFoam hotRoom, PISO with 2 correctors, 20 steps | ~7e-10 |
| hotRoomPimpleOuter | the same with the momentum predictor, 2 outer correctors, relaxation | ~1e-10 |
| BenardCells | buoyantBoussinesqPimpleFoam BenardCells, laminar, 40 steps | ~2e-10 |
| buoyantCavity | buoyantSimpleFoam buoyantCavity (10x40x4 cells), kOmegaSST, closed volume, iterations 21-25 | ~4e-7 |
| hotRoomCompressible | buoyantPimpleFoam hotRoom (10x5x10 cells), kEpsilon, p level from the mass, 10 steps | ~2e-8 |
| hotRoomCompressibleOuter | the same with 2 outer correctors and relaxation | ~4e-7 |
| hotRoomBuoyantKEpsilon | hotRoomCompressible with buoyantKEpsilon (max k 0.37 against 0.026 with kEpsilon) | ~7e-9 |

`test_buoyant` (ctest, also run by the GPU workflow) checks a still fluid at
the reference temperature (hydrostatic `p`), a heated square cavity (the
convection cell, bounded T, bit-for-bit repeatability) and the steady
solver on the same cavity; then the same for air with the compressible
solvers (hydrostatic settling, the heated cavity with bit-for-bit
repeatability, the steady solver's mass in the closed cavity).
