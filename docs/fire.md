# Fires and diffusion flames: fireFoam

`vela` runs a case whose `application` is `fireFoam` with the solver of
OpenFOAM v1912's fireFoam: transient buoyant reacting flow solved for
`p_rgh`, with a single-step global reaction, a turbulent combustion model,
radiation and the optional hydrostatic initialisation of `p_rgh`. The
Lagrangian cloud, the surface film and the pyrolysis regions of fireFoam
must be inactive (see [Not yet supported](#not-yet-supported)).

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
turns the combustion off. With `semiImplicit no` the specie sources are the
explicit `wFuel * stoich`; with `yes` they are split as in v1912 into an
implicit part on the specie and an explicit part on its residual
(`fresCorrect`). The heat release `Qdot = -qFuel R(Y_fuel)` feeds the
energy equation and is written as `Qdot`. EDM needs k and epsilon: the
kEpsilon family, or the LES model kEqn (epsilon = Ce k^1.5/delta).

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

## Not yet supported

Refused with an `unsupported [...]` error: active Lagrangian clouds
(`reactingCloud1Properties`), a surface film model, active pyrolysis
regions, `solvePrimaryRegion false`, `sensibleInternalEnergy`, other
combustion models, `consistent`, local time stepping and MRF zones.

## Validation

`tests/combustion/fire_validation.sh` runs the tutorial smallPoolFire2D
with OpenFOAM v1912 and VelaCFD: the EDM flame without radiation, with
fvDOM and greyMeanAbsorptionEmission, with semi-implicit
infinitelyFastChemistry, and with an adjustable time step. The scalars are
convected upwind and every equation is solved to 1e-13, and all fields
(including ph_rgh, G, qr and the ray intensities) agree to about 1e-11; the
gate compares at 1e-9, with must-fail controls (CH4 molecular weight +0.1%)
and a determinism gate.
