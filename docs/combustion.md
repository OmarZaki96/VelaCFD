# Multi-species flow: reactingFoam

`vela` runs `reactingFoam` cases: transient compressible flow of a gas
mixture with one transport equation per specie, following OpenFOAM v1912's
`reactingFoam` step by step. Finite-rate chemistry is not supported yet:
the case must switch it off (`chemistry off;` in
`constant/chemistryProperties`, or `combustionModel none;` /
`active false;` in `constant/combustionProperties`), and the reaction
rates and the heat release `Qdot` are then zero. Cases with chemistry on
are refused by name.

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

Mass fractions are read from `0/<specie>`, or from `0/Ydefault` for
species without a file. They are written at every write time, with `Qdot`
(zero). The density is neither read nor written, as in OpenFOAM's
reactingFoam.

## Algorithm

Per time step: the continuity equation, then the PIMPLE outer iterations of

1. the momentum equation (solved only with `momentumPredictor yes`);
2. the species equations `ddt(rho, Yi) + div(phi, Yi) - laplacian(muEff,
   Yi) == fvOptions`, one per specie but the inert one, solved with the
   `Yi` solver entry (no `Final` variant) and clipped at zero; the inert
   specie is `1 - sum` of the others, clipped at zero, on cells and
   assignable boundary faces;
3. the energy equation;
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

Refused by name until implemented: finite-rate chemistry, `heRhoThermo`
(rhoReactingFoam), `transonic`, `consistent`, local time stepping, and
`ddt(psi,p)` schemes other than Euler.

## Validation

`tests/combustion/reacting_validation.sh` runs the reactingFoam tutorial
counterFlowFlame2D (chemistry off) with OpenFOAM v1912 and with `vela
-strict`, and compares U, p, T, phi, the mass fractions and Qdot:

- with the tutorial's limitedLinear `div(phi,Yi_h)`, 50 steps of 1e-6 s,
  at 1e-5. The multivariate limiter reacts to values such as 1e-199 that
  a specie holds where it is otherwise zero, and those depend on the
  linear solver, so this case solves Yi, U and h without a preconditioner;
  the fields then agree to about 1e-6;
- with `div(phi,Yi_h) Gauss upwind` and the tutorial's adjustTimeStep and
  DILU solvers, to 2 ms, at 1e-8 (including the time steps);
- the same with RAS kEpsilon, to 1 ms, at 1e-8.

Each comparison has a must-fail control (the molecular weight of CH4
changed by 0.1%), and a determinism gate requires identical bytes from
two runs and different bytes after a one-ULP change.
