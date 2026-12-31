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
| `diffusion` | `C muEff |grad(Y_fuel) & grad(Y_oxidant)|` where both are >= 0 (`oxidant` defaults to O2; 0 if it is not a specie) |
| `FSD` | flame surface density (LES kEqn only): `|grad ft| pc omegaFuelBar`, below |
| `zoneCombustion` | another of these models (named in `constant/zoneCombustionProperties`) acting only in the cell zones `zones` of `zoneCombustionCoeffs` |

`EDMCoeffs` reads `semiImplicit`, `CEDC` and `Cd` (all required);
`infinitelyFastChemistryCoeffs` reads `semiImplicit` and `C`;
`diffusionCoeffs` reads `semiImplicit`, `C` and `oxidant`. With
`zoneCombustion`, v1912 takes only the model type from
`zoneCombustionProperties`: `active` and the `<model>Coeffs` still come
from `combustionProperties`, and the species sources and Qdot are zeroed
outside the zones. `active false`
turns the combustion off (not in OpenFOAM 13 and 14 cases, which have no such
entry). With `semiImplicit no` the specie sources are the
explicit `wFuel * stoich`; with `yes` they are split as in v1912 into an
implicit part on the specie and an explicit part on its residual
(`fresCorrect`). The heat release `Qdot = -qFuel R(Y_fuel)` feeds the
energy equation and is written as `Qdot`. OpenFOAM 13 and 14 evaluate it
after the species, with the new fuel mass fraction, and take `diffusion`'s
`muEff` with the thermo's density. EDM needs k and epsilon,
from the turbulence models listed for PaSR and EDC in
[combustion.md](combustion.md).

`FSDCoeffs` reads `semiImplicit`, `Cv`, `ftVarMin`, `fuel` and
`reactionRateFlameArea relaxation` with `relaxationCoeffs` (`C`, `alpha`
and a sub-dictionary named by `fuel` with `omega0`, `eta`, `sigmaExt`,
`omegaMin`). Each outer iteration it computes the mixture fraction `ft =
(s Y_fuel - (Y_O2 - 0.23))/(s + 0.23)`, the strain rate along its gradient
plus `alpha epsilon/k`, and solves the flame-area rate `FSDomega` (read
from `0/FSDomega`, solvers `FSDomega` and `FSDomegaFinal`, scheme
`div(phi,FSDomega)`, then clipped to [0, omega0]) with v1912's relaxation
source. The fuel rate integrates `FSDomega` over a beta pdf of ft (300
bins, variance `Cv delta^2 |grad ft|^2`) and a progress variable from the
first two product species (an inert specie on both sides of the reaction,
such as N2, counts, as in v1912). It needs `div(U)` (Gauss linear) in
fvSchemes. `ft` and `FSDomega` are written.

## Radiation

`constant/radiationProperties` may select `none`, `P1` or `fvDOM` (see
[radiation](heat-transfer.md), which also covers the banded models,
`constantScatter` and the `mixtureFractionSoot` soot field). With fvDOM,
`absorptionEmissionModel` may be `constantAbsorptionEmission` or
`greyMeanAbsorptionEmission` (among others): the
absorption coefficient is the sum over the listed species of their mole
fraction times `p / 1 atm` times a polynomial in T (or 1/T with
`invTemp true`), with the coefficients of the range that contains T
(`Tcommon` splits them); the emission coefficient equals it, and the
emission source is `EhrrCoeff Qdot`. A `lookUpTableFileName` other than
`none` is refused. As in fireFoam, radiation is corrected before the
energy equation (`solverFreq` applies).

## Heated walls

The gas side takes `externalWallHeatFluxTemperature` (all modes, with
`qr`), `externalTemperature`, `lumpedMassWallTemperature` and thermal wall
functions, with or without a pyrolysis region. Such a wall is updated before
every energy equation; the walls coupled to a region follow the region
instead.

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

The region follows the OpenFOAM version of the case where the versions
differ. In v1912 the pyrolysis gas never reaches the mapped flow rate of the
gas side (`phiGas` stays zero). v2412 and v2606 update `phiGas` in every step
and read it back on a restart, so the panel's fuel gas enters the flame. In
v2606 the first energy equation of a run takes a zero wall gradient.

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
Each side pairs its faces with the other side's nearest face to its own
face centre plus its `offset`/`offsets` (an internal panel extruded from a
baffle has the panel's thickness as offset on its far side).

`pyrolysisModel thermo` (fireFoam's compartmentFire) solves only the heat
conduction of an inert solid: `heSolidThermo` with `pureMixture` (the
`mixture` dictionary), `opaqueSolid` with `absorptionEmissionModel none`,
the enthalpy equation with `nNonOrthCorr` correctors as v1912's thermo
model, no species, chemistry or mesh motion. It reads `maxDi` but, as
v1912's, does not limit the time step, and has no `phiGas` (the gas walls
on the panel cannot use `mappedFlowRate`). The region writes `T` and `p`.
In both models the panel's outer faces may use
`externalWallHeatFluxTemperature` with `mode coefficient` (`h`, `Ta`,
`thicknessLayers`/`kappaLayers`, `emissivity`, `relaxation`; `kappaMethod
solidThermo`, `qr none`), which like v1912's does not fix the wall
temperature (the wall takes it from the enthalpy after each solve).

Decomposed runs (`-parallel`, the gas and the region each decomposed by
`decomposePar`, the region typically with `method structured` over its
coupled patches as the panel tutorials do) evolve each processor's part of
the region: the region's processor faces couple its cells to the
neighbouring processors' (conduction across them, with the faces'
conductivities from both sides), each side of a mapped wall pairs its
faces with the nearest face of the other side on any processor, and the
log's pyrolysis lines and the solid time-step limit are global (OpenFOAM's
gSum, gMin/gMax and returnReduce). `moveMesh true`, `qrHSource true` and a
film-covered panel are refused in decomposed runs.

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
(`nearestPatchFace`), and `inletOutlet` on the film's other patches. The
gas velocity on that patch may be `filmPyrolysisVelocityCoupled` (`phi`,
`rho`) instead of `mappedFlowRate`: the film's surface velocity where it is
wet (its `alpha`), the panel's outgassing velocity `-phiGas/(rho magSf)`
along the face normal elsewhere. `filmPyrolysisTemperatureCoupled` is not
supported: every coupled panel-side condition of v1912 requires the gas
temperature on the patch to be of its own type, so a gas temperature of
that type cannot be coupled to a solved panel.

## Water sprays

An OpenFOAM 13 or 14 fire, or any other transient `multicomponentFluid` case
with `p_rgh` (`PaSR`, `EDC`, `laminar` or no combustion, `hePsiThermo` or
`heRhoThermo`), may carry a particle cloud: the `clouds`
model of `constant/fvModels` with one `reactingCloud` or `sprayCloud`. The
droplets move once per time step on the gas of the step before; their mass,
momentum, vapour and heat enter the gas equations (`explicit` source schemes).
Cloud dispersion, cloud radiation, `semiImplicit` sources, more than one cloud
and local time stepping are refused. Other solvers without a cloud of their
own stop at a `clouds` model instead of running without it.

## Not yet supported

Refused with an `unsupported [...]` error: active Lagrangian clouds of v1912
to v2606 cases (`reactingCloud1Properties`), a surface film with the gas frozen
(`solvePrimaryRegion false`), other ODE solvers than `seulex` (with `useChemistrySolvers true`), solid
reactions with several left-hand-side species (with `useChemistrySolvers
true`), more than one pyrolysis zone, `sensibleInternalEnergy`, other combustion models,
`consistent` (supported in OpenFOAM 13 and 14 cases), local time
stepping (supported in OpenFOAM 13 and 14 cases without pyrolysis or film
regions, with `maxCo`, `maxDeltaT`, `minDeltaT`, `alphaTemp`, `alphaY`, the
smoothing and the damping of `multicomponentFluid`) and MRF zones.

## Validation

`tests/combustion/fire_settings_validation.sh` changes one setting at a time
in smallPoolFire2D (16 x 16 cells, a few steps): heated floors, the
adjustable time step, `SIMPLErho`, relaxation, turbulence models and their
coefficients, and the schemes of the viscous and species terms, and in a
hydrogen flame `meanVelocityForce`, `limitMag` and `Sct`, against stored fields of OpenFOAM v1912, v2412, 13 and 14. They agree to 1e-5 of
each field's range, which is also how far OpenFOAM moves from itself there
when T changes by 1e-12; the gate compares at 3e-5.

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
ODE chemistry), the same case with `pyrolysisModel thermo` panels losing
heat through `externalWallHeatFluxTemperature` (compartmentFire, the
tutorial that uses thermo, diverges in v1912 itself within three steps,
serial and parallel), and the flameSpreadWaterSuppressionPanel tutorial (the
film on the panel, 0.75 s at a fixed step). The panel's, the film's and the gas's fields, the moved points and
the log's pyrolysis lines agree to about 1e-12; the gate compares at
1e-9, with must-fail controls (Arrhenius A +0.1%, the wood's conductivity
+0.1%, the film's wet thickness +0.1%).
`tests/combustion/burning_states_validation.sh` starts from fields in which
OpenFOAM's fire already burns (the wall fire with film and panel in v1912,
v2412 and v2606, pool fires in v2412 and OpenFOAM 13, coal dust in OpenFOAM
13) and compares cells and patches after a few steps at 1e-6 with stored
OpenFOAM values. With the ODE chemistry the first step agrees exactly; after it
the rates, the change of the integrated masses over the step, turn the
1e-15 differences of T the conduction solve leaves into about 3e-7 (as
OpenFOAM does against itself with A changed by 1e-14), so that case
compares its later times at 1e-6.
