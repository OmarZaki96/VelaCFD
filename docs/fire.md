# Fires and diffusion flames: fireFoam

`vela` runs a case whose `application` is `fireFoam` with the solver of
OpenFOAM v1912's fireFoam: transient buoyant reacting flow solved for
`p_rgh`, with a single-step global reaction, a turbulent combustion model,
radiation and the optional hydrostatic initialisation of `p_rgh`. A
`reactingOneDim` pyrolysis region runs with the gas frozen
(`solvePrimaryRegion false`) or coupled to it (see
[Pyrolysis region](#pyrolysis-region)).
The Lagrangian cloud and the surface film of fireFoam must be inactive
(see [Not yet supported](#not-yet-supported)).

## Thermophysical model

`constant/thermophysicalProperties` must select `hePsiThermo` with
`singleStepReactingMixture`, `janaf` thermodynamics, `perfectGas`,
`sutherland` (or `const`) transport and `sensibleEnthalpy`, as the
tutorials do. The species and their thermodynamics are read from the
`foamChemistryFile` and `foamChemistryThermoFile`, which must hold exactly one
irreversible reaction (`irreversibleinfiniteReaction` in the tutorials).
The keywords `fuel` and `inertSpecie` name the fuel and the inert specie.

From that reaction, as v1912's singleStepReactingMixture:

- the stoichiometric coefficients per kg of fuel (`nu W / (|nu_fuel| W_fuel)`,
  negative for the reactants),
- the heat of combustion `qFuel` = sum over the reactants of `nu Hc W`
  minus the same over the products, per kg of fuel,
- the stoichiometric oxygen-fuel ratio `s` and air-fuel ratio
  (oxygen plus inert specie),
- the maximum product mass fractions of the complete combustion of a
  stoichiometric mixture.

As every multi-component mixture of OpenFOAM, the mass fractions are
divided by their sum at start-up. The division skips the boundary values of
fixedValue- and mixed-type conditions (inletOutlet, ...), so a fuel inlet
with a fixed mass fraction of 1 next to an inert specie of type
`calculated` keeps a sum above one there until the inert specie is next
recomputed, as in v1912.

## constant/combustionProperties

| model | reaction rate of the fuel |
| --- | --- |
| `EDM` (eddyDissipationDiffusionModel) | `rho min(Y_fuel, Y_O2/s) max(CEDC epsilon/k, Cd nuEff/delta^2)`, delta the cube root of the cell volume |
| `infinitelyFastChemistry` | `rho min(Y_fuel, Y_O2/s) / (C dt)` |

`EDMCoeffs` reads `semiImplicit`, `CEDC` and `Cd` (all required);
`infinitelyFastChemistryCoeffs` reads `semiImplicit` and `C`. `active false`
turns the combustion off. With `semiImplicit no` the specie sources are the
explicit `wFuel * stoich`; with `yes` they are split as in v1912 into an
implicit part on the specie and an explicit part on its residual
(`fresCorrect`). The heat release `Qdot = -qFuel R(Y_fuel)` feeds the
energy equation and is written as `Qdot`. EDM needs k and epsilon: the
kEpsilon family, or the LES model kEqn (epsilon = Ce k^1.5/delta).

## Radiation

`constant/radiationProperties` may select `none`, `P1` or `fvDOM` (see
[radiation](heat-transfer.md)). With fvDOM, `absorptionEmissionModel` may be
`constantAbsorptionEmission` or `greyMeanAbsorptionEmission`: the
absorption coefficient is the sum over the listed species of their mole
fraction times `p / 1 atm` times a polynomial in T (or 1/T with
`invTemp true`), with the coefficients of the range that contains T
(`Tcommon` splits them); the emission coefficient equals it, and the
emission source is `EhrrCoeff Qdot`. A `lookUpTableFileName` other than
`none` is refused. As in fireFoam, radiation is corrected before the
energy equation (`solverFreq` applies).

## Algorithm

Each time step, as fireFoam.C:

1. continuity (`rhoEqn`),
2. the PIMPLE outer loop: momentum with buoyancy
   (`-ghf snGrad(rho) - snGrad(p_rgh)`), then `YEEqn`: the combustion
   model, every specie except the inert one with
   `ddt(rho, Yi) + div(phi, Yi) - laplacian(alphaEff, Yi) == R(Yi)`, the
   inert specie as one minus the others, radiation, then the energy with
   `Qdot` and the radiation source,
3. the pressure corrector of fireFoam's pEqn.H:
   `ddt(psi, p_rgh) + ddt(psi, rho) gh + ddt(psi) pRef + div(phiHbyA) - laplacian(rhorAUf, p_rgh) = 0`,
   then `p = p_rgh + rho gh + pRef`,
4. turbulence, and `rho = thermo.rho()`.

`constant/pRef` (default 0) and `constant/hRef` are read. With
`hydrostaticInitialization yes` in `PIMPLE`, `0/ph_rgh` is read and, at
time 0, `nHydrostaticCorrectors` (default 5) solves of
`laplacian(rhof, ph_rgh) == div(phig)` set the hydrostatic pressure; the
result is written to `0/ph_rgh` and copied into `p_rgh`. The
`prghTotalHydrostaticPressure` condition (`p_rgh = ph_rgh - 0.5 rho |U|^2`
on inflow faces) needs that field. With `adjustTimeStep yes` the time step
follows fireFoam's setMultiRegionDeltaT (at most 1.2 times the previous one).

## Pyrolysis region

`constant/pyrolysisZones` with one active `reactingOneDim` zone adds the
solid region it names (`constant/<region>/polyMesh`, as
extrudeToRegionMesh writes it, coupled to the gas through `mappedWall` or
`mappedPatch` patches). Each step, before the gas, the region evolves as
OpenFOAM v1912's: the solid reactions (`irreversibleArrheniusSolidReaction`
with `Tcrit`; `useChemistrySolvers false` takes the rates of the current
state, `useChemistrySolvers true`, the default, integrates each cell's
solid and gas masses and a temperature that follows the heat of reaction
over the step with the `ode` chemistry solver's `seulex` as v1912 does,
from `initialChemicalTimeStep`, `absTol` and `relTol` in
`chemistryProperties`), the mass loss
(`moveMesh true` shrinks each one-dimensional column along the coupled
face normal and writes `meshPhi` and the moved points; `moveMesh false`
solves the solid density), the in-depth radiation (`qrHSource`, with
`opaqueSolid` and `greyMeanSolidAbsorptionEmission`), the solid species and
the enthalpy equation with `nNonOrthCorr` correctors. The solid thermo is
`heSolidThermo` with `reactingMixture`, `constIso` transport, `hConst`
thermo, `rhoConst` and `sensibleEnthalpy`. Temperature conditions:
`fixedValue`, `zeroGradient` and `fixedIncidentRadiation`
(`kappaMethod solidThermo`). The time step honours `maxDi` through
fireFoam's multi-region time step, and the region writes `T`, `p`, `qr`,
the species and their initial masses (`<Y>0`), `rho`, `chemistryQdot` and
`phiGas` at each write time; the log has OpenFOAM's pyrolysis lines and
totals.

With the gas solved (`solvePrimaryRegion true`) the region evolves at the
start of each step, before the gas, and the two couple through the mapped
walls: `compressible::turbulentTemperatureRadCoupledMixed` on both sides
(the panel with `kappaMethod solidThermo` and `qrNbr qr`, the gas with
`kappaMethod fluidThermo` and its own radiative flux `qr`), the gas walls'
emissivity from the panel's solid (`opaqueDiffusive` with
`solidAbsorption` in `boundaryRadiationProperties`, grey fvDOM walls),
`mappedFlowRate` on the gas velocity (from the region's `phiGas`, which
v1912's reactingOneDim never updates: it stays zero) and
`totalFlowRateAdvectiveDiffusive` on the fuel. A `mappedField` qr in the
panel keeps its file value (v1912 only evaluates it with `qrHSource`).

## Surface film on the panel

With `constant/surfaceFilmProperties` active (the thermo film of
[Surface films](lagrangian.md#surface-films), with the gas solved), the film
evolves after the cloud and before the pyrolysis region in each step, its
evaporated mass enters the gas continuity, pressure, vapour and energy
equations, and the time step also follows the film Courant number. The
wall between the gas, the film and the panel uses
`filmPyrolysisRadiativeCoupledMixed` on both sides of the panel's coupled
patch (`filmDeltaDry`, `filmDeltaWet`, `convectiveScaling`, `qr`): with
`ratio` the film's wetness between the dry and wet thicknesses, the wall
takes the film temperature by convection (the film's wall heat transfer
coefficient, `ratio`) and the gas radiation (`1 - ratio`) as v1912 does. The
film temperature `Tf` may be `mappedField` from the panel's `T` on that patch
(`nearestPatchFace`), and `inletOutlet` on the film's other patches.

## Not yet supported

Refused with an `unsupported [...]` error: active Lagrangian clouds
(`reactingCloud1Properties`), a surface film with the gas frozen
(`solvePrimaryRegion false`), other ODE solvers than `seulex` (with `useChemistrySolvers true`), solid
reactions with several left-hand-side species (with `useChemistrySolvers
true`), more than one pyrolysis zone, `sensibleInternalEnergy`, other combustion models,
`consistent`, local time stepping and MRF zones.

## Validation

`tests/combustion/fire_validation.sh` runs the tutorial smallPoolFire2D
with OpenFOAM v1912 and VelaCFD: the EDM flame without radiation, with
fvDOM and greyMeanAbsorptionEmission, with semi-implicit
infinitelyFastChemistry, and with an adjustable time step. The scalars are
convected upwind and every equation is solved to 1e-13, and all fields
(including ph_rgh, G, qr and the ray intensities) agree to about 1e-11; the
gate compares at 1e-9, with must-fail controls (CH4 molecular weight +0.1%)
and a determinism gate.

`tests/combustion/pyrolysis_validation.sh` runs the tutorial
simplePMMApanel (3000 s, the columns shrinking), a restart of it from
OpenFOAM's 1000 s, and the panel with oppositeBurningPanels' wood/char
solid (`moveMesh false`, 100 s), the same panel with the ODE chemistry
starting at 600 K (10 s), and the oppositeBurningPanels tutorial on a
coarser mesh with the panels coupled to the gas (20 steps, the tutorial's
ODE chemistry), and the flameSpreadWaterSuppressionPanel tutorial (the
film on the panel, 0.75 s at a fixed step). The panel's, the film's and the gas's fields, the moved points and
the log's pyrolysis lines agree to about 1e-12; the gate compares at
1e-9, with must-fail controls (Arrhenius A +0.1%, the wood's conductivity
+0.1%, the film's wet thickness +0.1%). With the ODE chemistry the first step agrees exactly; after it
the rates, the change of the integrated masses over the step, turn the
1e-15 differences of T the conduction solve leaves into about 3e-7 (as
OpenFOAM does against itself with A changed by 1e-14), so that case
compares its later times at 1e-6.
