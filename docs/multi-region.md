# Multi-region heat transfer: chtMultiRegionSimpleFoam and chtMultiRegionFoam

`vela` runs `chtMultiRegionSimpleFoam` (steady) and `chtMultiRegionFoam`
(transient) cases with `velaChtMultiRegionSimple` and `velaChtMultiRegion`.
This first part covers **solid regions** and the coupling between regions;
fluid regions need the buoyant (`p_rgh`) fluid solver and are refused by
name (`fluidRegions`) until it lands.

```bash
vela -case path/to/case                     # application chtMultiRegionFoam
velaChtMultiRegionSimple -case path/to/case # direct entry point, same options
```

## Case layout

As OpenFOAM's multi-region cases (for example the `multiRegionHeater`
tutorial after `splitMeshRegions -cellZones`):

| File | Content |
|---|---|
| `constant/regionProperties` | `regions ( fluid () solid (heater leftSolid ...) );` |
| `constant/<region>/polyMesh` | the region's mesh |
| `constant/<region>/thermophysicalProperties` | `heSolidThermo` |
| `<time>/<region>/T`, `p` | the region's fields (written back the same way) |
| `system/<region>/fvSchemes`, `fvSolution` | the region's schemes, solvers (`h`, `hFinal`), `SIMPLE`/`PIMPLE` and relaxation |
| `constant/<region>/fvOptions` or `system/<region>/fvOptions` | the region's finite-volume options (optional) |
| `system/controlDict`, `system/fvSolution` | time control; `PIMPLE/nOuterCorrectors` (transient) |

Solid thermophysical model: `heSolidThermo` with `pureMixture`,
`constIso` (`kappa`), `hConst` (`Cp`, `Hf`), `rhoConst` (`rho`) and
`sensibleEnthalpy`.

## Algorithm

Each iteration (steady) or outer corrector (transient) solves the solid
regions in the order of the `solid` list, as OpenFOAM v1912:

- steady: `-laplacian(alpha, h) = fvOptions(rho, h)`;
- transient: `ddt(rho, h) - laplacian(alpha, h) = fvOptions(rho, h)`
  (Euler), with the `hFinal` solver on the final outer corrector;
- the equation is relaxed with `relaxationFactors/equations/h` (`hFinal`
  on the final outer corrector, unrelaxed when absent), constrained by the
  options, solved, and the options correct `h`;
- `nNonOrthogonalCorrectors` from the region's `SIMPLE`/`PIMPLE` dictionary;
- then `T` from `h` and the `Min/max T` line.

`alpha = kappa/Cp`. With `adjustTimeStep yes`, the time step follows the
solid diffusion number (`maxDi`, default 10; `maxDeltaT`): the largest
`deltaCoeffs^2 kappa/(rho Cp) deltaT` over a region's faces, including its
boundary faces. The first step is reduced to reach `maxDi`; later steps grow
by at most 20%.

## Coupling between regions

Regions meet at `mappedWall` patches (`sampleMode nearestPatchFace`,
`sampleRegion`, `samplePatch`, as `splitMeshRegions` writes them). Each
face is matched once to the nearest face centre of the sample patch. The
temperature condition
`compressible::turbulentTemperatureCoupledBaffleMixed` (`Tnbr T`,
`kappaMethod solidThermo`) is a mixed condition updated whenever the
region's energy equation is assembled:

- reference value: the temperature of the neighbour region's cell behind the
  matched face;
- reference gradient: 0;
- value fraction: `nbrKDelta/(nbrKDelta + KDelta)`, `KDelta = kappa *
  deltaCoeffs` on each side.

The enthalpy takes the corresponding `mixedEnergy` condition. Regions solved
later in an iteration see the temperatures the earlier ones just computed.

## Finite-volume options in solid regions

Each region reads its own options, `constant/<region>/fvOptions` or else
`system/<region>/fvOptions`, and applies those that act on `h`, as described in
[fv-options.md](fv-options.md): `scalarSemiImplicitSource`,
`limitTemperature` and `fixedTemperatureConstraint` (validated below), and
`jouleHeatingSource`. Options that need a flow field (`buoyancyEnergy`,
`viscousDissipation`, momentum sources) have nothing to act on in a solid.

`jouleHeatingSource` (as the `jouleHeatingSolid` tutorial) heats a solid
by an electric current. Each time the energy equation is assembled it
solves `laplacian(sigma, V) = 0` for the electric potential
`jouleHeatingSource:V` (solver `jouleHeatingSource:V`, `...:VFinal` on the
final outer corrector; relaxed as an equation if a factor is given) and adds
`sigma |grad V|^2` to the energy equation. The electrical conductivity
`jouleHeatingSource:sigma` is read from the start time, or given as a
Function1 of temperature (`sigma` in the coefficients, for example a
`table`), which is evaluated in every cell and on every boundary face. Both
fields are written with the solution. `anisotropicElectricalConductivity
yes` is refused.

## Not yet supported

Refused by name until implemented: fluid regions; `interRegion` options;
decomposed (`-parallel`) runs;
`thicknessLayers`/`kappaLayers` (contact resistance) and radiation (`qr`)
in the coupled condition (unread entries are reported); `kappaMethod`
other than `solidThermo`; anisotropic solids; offsets between mapped
patches; cyclic patches in regions; time schemes other than Euler.

## Validation

`tests/cht/cht_validation.sh` builds a multi-region case the way the
`multiRegionHeater` tutorial is built (blockMesh, topoSet cell zones,
`splitMeshRegions -cellZones`): three solids of conductivity 80, 8 and 20
side by side, a 500 K wall under the heater and 300 K / 400 K ends. It runs
OpenFOAM v1912 and `vela -strict` and compares T in every region:

| Case | Solver | Max relative difference |
|---|---|---|
| steadySolids (30 iterations, h relaxed 0.7) | chtMultiRegionSimpleFoam | 2e-12 |
| transientSolids (40 steps of 50 s) | chtMultiRegionFoam | 2e-12 |
| adaptiveSolids (`maxDi 2`, 128 steps) | chtMultiRegionFoam | 2e-12, identical time steps |
| heatSourceSolids (heat source, limitTemperature, fixedTemperatureConstraint) | chtMultiRegionSimpleFoam | 3e-12 |
| heatSourceTransient (same options, two outer correctors) | chtMultiRegionFoam | 3e-12 |
| jouleHeating (`jouleHeatingSolid` tutorial, 20 iterations) | chtMultiRegionSimpleFoam | T 2e-12, V identical |
| jouleHeatingSigmaT (sigma a table of T) | chtMultiRegionSimpleFoam | T 2e-12, V 7e-12 |
| jouleHeatingTransient (20 steps of 20 s) | chtMultiRegionFoam | T 2e-12, V identical |

Each comparison has a must-fail control (one region's conductivity x 1.001,
or the applied voltage x 1.001 in the Joule heating cases, must fail), and a determinism gate runs the transient case twice with
binary output (identical bytes) and once with a conductivity changed by one
ULP (different bytes). The ctest `test_cht_multi_region` solves a
two-material bar on any device and checks the exact piecewise-linear
profile.
