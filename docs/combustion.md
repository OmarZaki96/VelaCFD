# Multi-species flow: reactingFoam

`vela` runs `reactingFoam` cases: transient compressible flow of a gas
mixture with one transport equation per specie and finite-rate chemistry,
following OpenFOAM v1912's `reactingFoam` step by step.

```bash
vela -case path/to/counterFlowFlame2D   # application reactingFoam
```

## Thermophysical models

`constant/thermophysicalProperties`, `thermoType`:

| Entry | Supported |
|---|---|
| `type` | `hePsiThermo` |
| `mixture` | `multiComponentMixture`, `reactingMixture` |
| `transport` | `sutherland` (`As`, `Ts`) |
| `thermo` | `janaf` (`Tlow`, `Thigh`, `Tcommon`, `highCpCoeffs`, `lowCpCoeffs`) |
| `equationOfState` | `perfectGas` |
| `specie` | `specie` (`molWeight`) |
| `energy` | `sensibleEnthalpy` (`h`), `sensibleInternalEnergy` (`e`) |

`reactingMixture` reads the species and their properties through
`foamChemistryReader` (`foamChemistryFile`, `foamChemistryThermoFile`,
with `<constant>` and `$FOAM_CASE` expanded); `multiComponentMixture` takes
`species` and one dictionary per specie from `thermophysicalProperties`.
`inertSpecie` names the specie that is not solved for.

The mixture properties of each cell and boundary face are OpenFOAM's
mass-fraction weighted sums: the molecular weight from `1/sum(Y/W)`, the
janaf coefficients and the Sutherland `As` and `Ts` weighted by the mass
fractions. The janaf coefficients switch at `Tcommon`, the sensible
enthalpy is the absolute one minus the enthalpy of formation at 298.15 K,
and the temperature iteration clamps each iterate to `[Tlow, Thigh]`, as
OpenFOAM. The energy boundary conditions include OpenFOAM's
composition correction on gradient and mixed patches (the energy of the
face mixture minus that of the cell's mixture at the face temperature).

## Chemistry

`constant/combustionProperties`: `combustionModel laminar` (with
`integrateReactionRate yes`, the default), or `none` / `active false` for
no reactions. `constant/chemistryProperties`:

| Entry | Supported |
|---|---|
| `chemistry` | `on`, `off` |
| `chemistryType` | `solver EulerImplicit` (`method standard`) |
| `EulerImplicitCoeffs` | `cTauChem`, `equilibriumRateLimiter` |
| `initialChemicalTimeStep`, `maxChemicalTimeStep`, `Treact` | as OpenFOAM |

Reactions come from the `foamChemistryFile` (`reactingMixture`):
`irreversibleArrheniusReaction` (`A`, `beta`, `Ta`), with stoichiometric
coefficients and optional `^exponent`s. Other reaction types and chemistry
solvers are refused by name.

Each outer iteration, before the species equations, every cell with `T >
Treact` integrates its molar concentrations `c = rho Y/W` over the time step
with OpenFOAM's EulerImplicit sub-steps: the linearised rates and the
time-step estimate (`cTauChem` times the shortest depletion time), an
implicit Euler step solved by LU decomposition with row-scaled pivoting,
and the temperature of each sub-step from the absolute enthalpy of the
mixture. The cell's chemical time step carries over to the next step. The
reaction rates `RR = (c - c0) W / deltaT` are the sources of the species
equations, and `Qdot = -sum Hc RR` (`Hc` the enthalpy of formation) the
source of the energy equation. One GPU thread integrates one cell.

Mass fractions are read from `0/<specie>`, or from `0/Ydefault` for
species without a file. They are written at every write time, with
`Qdot`. The density is neither read nor written, as in OpenFOAM's
reactingFoam.

## Algorithm

Per time step: the continuity equation, then the PIMPLE outer iterations of

1. the momentum equation (solved only with `momentumPredictor yes`);
2. the chemistry, then the species equations `ddt(rho, Yi) + div(phi, Yi) -
   laplacian(muEff, Yi) == R(Yi) + fvOptions`, one per specie but the inert one, solved with the
   `Yi` solver entry (no `Final` variant) and clipped at zero; the inert
   specie is `1 - sum` of the others, clipped at zero, on cells and
   assignable boundary faces;
3. the energy equation, with `Qdot`;
4. the pressure correctors in reactingFoam's form: `rho = thermo.rho()`,
   `phiHbyA = flux(rho*HbyA) + rhorAUf*ddtCorr(rho, U, phi)`, `fvm::ddt(psi,
   p) + div(phiHbyA) - laplacian(rhorAUf, p)`, then the continuity
   equation, the velocity corrector and `rho = thermo.rho()`;

and the turbulence correction. `muEff` is `mu + rho*nut` (`mu` when
laminar). Laminar flow and the compressible RAS and LES models of
[compressible.md](compressible.md) are supported.

`div(phi,Yi_h)` is one multivariate convection scheme for all species and
the energy: `upwind`, `linear`, or a TVD limited scheme (`limitedLinear`,
`vanLeer`, ...), whose limiter is the smallest over all species and the
energy, face by face, and blends linear and upwind weights.

## Not yet supported

Refused by name until implemented: reversible, third-body and fall-off
reactions, the ODE chemistry solvers, TDAC, turbulent combustion models
(EDC, PaSR), `heRhoThermo`
(rhoReactingFoam), `transonic`, `consistent`, local time stepping, and
`ddt(psi,p)` schemes other than Euler.

## Validation

`tests/combustion/reacting_validation.sh` runs the reactingFoam tutorial
counterFlowFlame2D with OpenFOAM v1912 and with `vela -strict`, and
compares U, p, T, phi, the mass fractions and Qdot (chemistry off unless
stated):

- with the tutorial's limitedLinear `div(phi,Yi_h)`, 50 steps of 1e-6 s,
  at 1e-5. The multivariate limiter reacts to values such as 1e-199 that
  a specie holds where it is otherwise zero, and those depend on the
  linear solver, so this case solves Yi, U and h without a preconditioner;
  the fields then agree to about 1e-6;
- with `div(phi,Yi_h) Gauss upwind` and the tutorial's adjustTimeStep and
  DILU solvers, to 2 ms, at 1e-8 (including the time steps);
- the same with the tutorial's chemistry on, to 0.1 s, where the flame
  forms in the mixing layer (Qdot about 1e8 W/m^3), at 1e-7 (in practice
  about 1e-9);
- the upwind case with RAS kEpsilon, to 1 ms, at 1e-8.

Each comparison has a must-fail control (the molecular weight of CH4
changed by 0.1%), and a determinism gate requires identical bytes from
two runs and different bytes after a one-ULP change.
