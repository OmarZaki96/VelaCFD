# Solvers: velaSimple and velaPimple

VelaCFD's incompressible solvers run OpenFOAM case directories unchanged and
follow OpenFOAM's algorithms step by step, so logs and results can be
compared directly. Everything inside the iteration loop runs on the device;
only scalar residuals and diagnostics are copied to the host.

| VelaCFD | OpenFOAM | Algorithm | fvSolution dictionary |
|---|---|---|---|
| `velaSimple` | `simpleFoam` | steady SIMPLE, SIMPLEC (`consistent yes`) | `SIMPLE` |
| `velaPimple` | `pimpleFoam`, `pisoFoam` | transient PIMPLE; PISO with `nOuterCorrectors 1` | `PIMPLE` (or `PISO`) |

```bash
velaSimple -case path/to/pitzDaily
velaPimple -case path/to/cavity
```

Both read `system/controlDict`, `fvSchemes`, `fvSolution`,
`constant/polyMesh`, `constant/transportProperties` (or
`physicalProperties`), `constant/turbulenceProperties` (or
`momentumTransport`; laminar if absent), and `p`, `U` and optionally `phi`
from the start time. They write `U`, `p` and `phi` (plus model fields) into
time directories that OpenFOAM and ParaView read.

## Algorithm (src/solvers)

Momentum (`UEqn.H`): `ddt(U) + div(phi,U) + turbulence->divDevReff(U)`, with
`divDevReff = -div(nuEff*dev2(T(grad(U)))) - laplacian(nuEff,U)`, relaxed
with the `equations` factor, then `solve(UEqn == -grad(p))` when
`momentumPredictor` is on (default).

Pressure (`pEqn.H`), Rhie-Chow through the HbyA flux:

1. `rAU = 1/A`, `HbyA = constrainHbyA(rAU*H, U, p)` (fixed-value U patches
   keep U on the boundary).
2. `phiHbyA = flux(HbyA)`, plus `interpolate(rAU)*ddtCorr(U, phi)` for
   transient runs (Euler and backward forms, with OpenFOAM's
   `ddtCouplingCoeff`, zero on fixed-value patches).
3. `adjustPhi` when p has no fixed level.
4. SIMPLEC: `rAtU = 1/(1/rAU - H1)` (PIMPLE limits it to `0.1/rAU`), with the
   matching `phiHbyA` and `HbyA` corrections.
5. `constrainPressure`: `fixedFluxPressure` gradients from `phiHbyA`.
6. Non-orthogonal loop on `laplacian(rAtU, p) == div(phiHbyA)`, with
   `setReference` from `pRefCell`/`pRefPoint` and `pRefValue`; the final
   pass sets `phi = phiHbyA - pEqn.flux()`.
7. Continuity errors, explicit `p` relaxation (`fields` factor), and
   `U = HbyA - rAtU*grad(p)`.

Controls honoured: `nNonOrthogonalCorrectors`, `consistent`,
`momentumPredictor`, `residualControl` (SIMPLE; first initial residual of
each field, largest component for vectors), `nOuterCorrectors`,
`nCorrectors`, `turbOnFinalIterOnly`; solver dictionaries `<field>` and
`<field>Final` (final outer iteration; for PISO cases only `pFinal`);
controlDict `deltaT`, `endTime`, `writeControl` (`timeStep`, `runTime`,
`adjustableRunTime`), `writeInterval`, `purgeWrite`, `adjustTimeStep`,
`maxCo`, `maxDeltaT`.

Relaxation on the final PIMPLE outer iteration uses only `<name>Final`
factors (regex keys and `default` included), so it is unrelaxed unless such
a factor is given. This matches OpenFOAM v1912 and current OpenFOAM-dev.

## Validation

Compared with OpenFOAM v1912 (Ubuntu 24.04 `openfoam` package) on the same
meshes, with linear-solver tolerances tightened to 1e-12 so that differences
in solver iteration paths do not hide discretisation differences:

| Case | Settings | Result |
|---|---|---|
| cavity, pimpleFoam | PISO (1 outer, 2 correctors), Euler, linear | U, p, phi identical to printed precision after 100 steps |
| cavity, pimpleFoam | backward, 3 outer correctors, SIMPLEC, U/p relaxation, adjustable time step with `adjustableRunTime` writes, linearUpwind | identical time-step sequence and fields |
| pitzDaily, simpleFoam, laminar (nu = 1e-3) | tutorial schemes (bounded linearUpwind, SIMPLEC, GAMG) | identical residual history; U and p identical to printed precision |

With the tutorials' own tolerances the residual histories differ in the third
digit because the linear solvers take different paths (multicolour smoothers
and GPU-oriented GAMG agglomeration, see `numerics.md`); converged fields
agree. On laminar pitzDaily the GPU-oriented GAMG needs more iterations per
pressure solve than OpenFOAM's (46 vs 18 on the first iteration), and
`residualControl` is reached after 294 instead of 253 iterations.

`tests/solvers/test_incompressible.cpp` runs in CI: the cavity against
OpenFOAM values, and plane Poiseuille flow (SIMPLE and SIMPLEC) against the
analytical profile. `tests/io/openfoam_compat.sh` additionally runs both
solvers against a real OpenFOAM installation on generated tutorial cases.

## Notes and differences

- `icoFoam` cases run with `velaPimple` (PISO dictionary, no
  `div((nuEff*dev2(T(grad(U)))))` entry needed); the result is pimpleFoam's,
  which differs slightly from icoFoam's.
- `pRefPoint` selects the cell whose centre is nearest the point.
- The Uy residual in the first iteration of 2D cases is round-off noise in
  both codes (the right-hand side is ~1e-18), so it differs between them.
- Not yet implemented: turbulence models (k-epsilon, k-omega SST and wall
  functions are next), fvOptions, MRF, moving meshes, function objects.
