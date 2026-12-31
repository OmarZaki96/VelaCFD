# Multi-species flow: reactingFoam, rhoReactingFoam, rhoReactingBuoyantFoam

`vela` runs `reactingFoam`, `rhoReactingFoam` and `rhoReactingBuoyantFoam` cases: transient
compressible flow of a gas mixture with one transport equation per specie
and finite-rate chemistry, following OpenFOAM v1912's solvers step by step.

```bash
vela -case path/to/counterFlowFlame2D   # application reactingFoam
```

`rhoReactingFoam` is reactingFoam with `heRhoThermo` (the density is
stored by the thermo and corrected after each pressure solution, within
`rhoMin` and `rhoMax`) and rhoPimpleFoam's pressure corrector
(`psi*correction(fvm::ddt(p))`, `interpolate(rho)*flux(HbyA)`); the
chemistry uses the thermo's density.

`rhoReactingBuoyantFoam` is rhoReactingFoam with gravity
(`constant/g`, optional `constant/hRef`) in the p_rgh form of
buoyantPimpleFoam: `p_rgh` is solved (`p = p_rgh + rho gh`, `p_rgh` reset
to `p - rho gh` at start), the momentum predictor and the flux carry
`-ghf snGrad(rho)`, and the pressure corrector is
`ddt(rho) + psi*correction(ddt(p_rgh)) + div(phiHbyA) - laplacian(rhorAUf,
p_rgh)` without a pressure reference, pressure limits or `rhoMin`/`rhoMax`
(as in v1912). The energy equation is reactingFoam's (no `rho U.g` term).
v1912 marks `p` rather than `p_rgh` as flux-required, so OpenFOAM itself
needs `fluxRequired { p_rgh; }` in `system/fvSchemes`; VelaCFD accepts the
case either way.

## Local time stepping

With `ddtSchemes { default localEuler; }` (the counterFlowFlame2DLTS
tutorial) the three solvers follow v1912's reactingFoam `setRDeltaT.H`:
each cell's reciprocal time step is the flow scale
`sum|phi| / (2 maxCo V rho)` (`maxCo` required), at least `1/maxDeltaT`;
with `alphaTemp` below 1 also the temperature scale
`|Qdot| / (alphaTemp rho Cp T)`, and with `alphaY` below 1 the composition
scale `|R(Yi)| / (Yref_i alphaY rho V)` over the species named in the
`Yref` subdictionary of PIMPLE. It is then smoothed
(`rDeltaTSmoothingCoeff`, default 1) and damped from the third iteration
(`rDeltaTDampingCoeff`, default 1). The `laminar` and `PaSR` models
integrate each cell's chemistry over its own time step, capped by
`<model>Coeffs/maxIntegrationTime`. The log prints the time scales as
OpenFOAM does, and `rDeltaT` is written with the results. Not with
decomposed runs or coupled patches (as rhoPimpleFoam).

## Thermophysical models

`constant/thermophysicalProperties`, `thermoType`:

| Entry | Supported |
|---|---|
| `type` | `hePsiThermo` (reactingFoam), `heRhoThermo` (rhoReactingFoam) |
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
`integrateReactionRate yes`, the default), `PaSR`, `EDC`,
`diffusionMulticomponent`, or one of the single-step models `EDM`,
`infinitelyFastChemistry` and `diffusion`; `none` / `active false` for no
reactions. OpenFOAM 13 and 14 have no `active` entry, and it is ignored in
their cases.

- `EDM`, `infinitelyFastChemistry`, `diffusion`: the rates of
  [fire.md](fire.md#constantcombustionproperties), with one reaction and no
  chemistry solver. v1912 to v2606 cases need the mixture
  `singleStepReactingMixture` (with `fuel`); OpenFOAM 13 and 14 cases give the
  `reaction` in `combustionProperties` (14: `reactionProperties`) and `fuel`
  in `physicalProperties`. The species need janaf thermo.

- `diffusionMulticomponent` (`diffusionMulticomponentCoeffs`: per reaction
  `fuels`, `oxidants`, `oxidantRes`, and optionally `Ci` (1), `YoxStream`
  (0.23), `YfStream` (1), `sigma` (0.02), `ftCorr` (0); `alpha` (1);
  `laminarIgn` must be off): the chemistry is not integrated. Each
  reaction's fuel rate is `Ci muEff (1 + (Yox/max(oxidantRes, 1e-3))^2)
  G(ft) |grad(Yfuel) & grad(Yox)|` where both mass fractions are positive,
  `G` a Gaussian of width `sigma` around the stoichiometric mixture
  fraction (plus `ftCorr`), times `alpha` (v1912 relaxes it against a
  stored zero field). The species rates follow from the reaction's
  stoichiometry and the heat release from the chemistry model, so the
  chemistry must be on.

- `PaSR` (`PaSRCoeffs`: `Cmix`): the laminar rates times the reacting
  fraction `kappa = tc/(tc + tk)`, `tk = Cmix sqrt(muEff/(rho epsilon))`,
  with the chemical time scale `tc` of the chemistry model.
- `EDC` (`EDCCoeffs`: `version` v1981, v1996, v2005 (default) or v2016,
  `C1`, `C2`, `Cgamma`, `Ctau`, `exp1`, `exp2`): the chemistry is
  integrated over the fine-structure residence time `tauStar` of each
  cell, and the rates are scaled by `kappa` from the fine-structure length
  fraction `gammaL`; v2016 makes `Ctau` and `Cgamma` depend on the
  Damköhler and turbulence Reynolds numbers. With `chemistry off`, EDC
  v1981 to v2005 still compute and write `kappa` and give no reaction
  rates, as v1912 (SandiaD_LTS's test run); v2016 and PaSR need the
  chemistry's time scale and are refused then. With `active false` in
  `combustionProperties`, PaSR and EDC write their `kappa` as zero and
  give no reaction rates (chokedNozzle).

Both need `k` and `epsilon`. The kEpsilon family and the Reynolds-stress
models solve for epsilon; with kOmega, kOmega2006 and kOmegaSST (and its
DES forms) it is `betaStar k omega`, with the LES models Smagorinsky, WALE,
kEqn and dynamicKEqn `Ce k^1.5/delta`. Laminar flow is refused. They write `kappa` as `<model><psiReactionThermo>:kappa`
(`rhoReactionThermo` for rhoReactingFoam), as OpenFOAM does. `rho` in
their formulas is the solver's density, as OpenFOAM's
`combustionModel::rho()`. `constant/chemistryProperties`:

| Entry | Supported |
|---|---|
| `chemistry` | `on`, `off` |
| `chemistryType` | `solver EulerImplicit` or `ode` (`method standard`); not read in OpenFOAM 14 cases, which use the `ode` dictionary |
| `EulerImplicitCoeffs` | `cTauChem`, `equilibriumRateLimiter` |
| `odeCoeffs` | `solver seulex`, `Rosenbrock12`, `Rosenbrock23`, `Rosenbrock34`, `rodas23`, `rodas34`, `SIBS`, `EulerSI`, `Euler`, `Trapezoid`, `RKCK45`, `RKF45` or `RKDP45`; `absTol`, `relTol`, `maxSteps`; all but seulex and SIBS also `safeScale`, `alphaIncrease`, `alphaDecrease`, `minScale`, `maxScale` |
| `initialChemicalTimeStep`, `maxChemicalTimeStep`, `Treact` | as OpenFOAM |

Reactions come from the `foamChemistryFile` (`reactingMixture`), with
stoichiometric coefficients and optional `^exponent`s, irreversible or
reversible:

| Type | Rate |
|---|---|
| `(ir)reversibleArrheniusReaction` | `A T^beta exp(-Ta/T)` |
| `(ir)reversiblethirdBodyArrheniusReaction` | `M` times Arrhenius, `M = sum eff_i c_i` (`coeffs` or `defaultEfficiency`) |
| `(ir)reversibleArrheniusLindemannFallOffReaction` | `kInf Pr/(1 + Pr)`, `Pr = k0 M/kInf` |
| `(ir)reversibleArrheniusTroeFallOffReaction` | the same times Troe's `F` (`alpha`, `Tsss`, `Ts`, `Tss`) |
| `(ir)reversibleArrheniusSRIFallOffReaction` | the same times the SRI `F = d (a exp(-b/T) + exp(-T/c))^X T^e`, `X = 1/(1 + log10(max(Pr, SMALL))^2)` |
| `(ir)reversibleArrhenius{Lindemann,Troe,SRI}ChemicallyActivatedReaction` | `k0/(1 + Pr) F`; as in v1912, `k0`, `kInf`, `F` and the efficiencies are all read from the reaction's own entries, so `k0 = kInf` |
| `(ir)reversibleLandauTellerReaction` | Arrhenius times `exp(B/T^(1/3) + C/T^(2/3))` |
| `(ir)reversibleJanevReaction` | Arrhenius times `exp(sum b_n log(T)^n)`, `b` nine coefficients |
| `(ir)reversiblepowerSeriesReaction` | Arrhenius times `exp(sum coeffs_n/T^n)`, four coefficients |
| `(ir)reversibleLangmuirHinshelwoodReaction` | `K0/(T (1 + K1 c_CO + K2 c_C3H6)^2 (1 + K3 c_CO^2 c_C3H6^2) (1 + K4 c_NO^0.7))`, `Ki = A_i exp(-Ta_i/T)` from `coeffs` (five `(A Ta)` pairs); the mechanism must have the species CO, C3H6 and NO |
| `nonEquilibriumReversible{Arrhenius,thirdBodyArrhenius,LandauTeller,Janev,powerSeries}Reaction` | forward and reverse rates each from their own `forward` / `reverse` sub-dictionary |

The reverse rate of a reversible reaction is `kf/max(Kc, 1e-6)`, with the
equilibrium constant from the Gibbs energy of the reaction's janaf thermo
(products minus reactants, as OpenFOAM builds it). Other reaction types
and chemistry solvers are refused by name.

Each outer iteration, before the species equations, every cell with `T >
Treact` integrates its molar concentrations `c = rho Y/W` over the time step
with OpenFOAM's EulerImplicit sub-steps: the linearised rates and the
time-step estimate (`cTauChem` times the shortest depletion time), an
implicit Euler step solved by LU decomposition with row-scaled pivoting,
and the temperature of each sub-step from the absolute enthalpy of the
mixture. The cell's chemical time step carries over to the next step. The
reaction rates `RR = (c - c0) W / deltaT` are the sources of the species
equations, and `Qdot = -sum Hc RR` (`Hc` the enthalpy of formation) the
source of the energy equation. With `solver ode`, the concentrations,
the temperature and the pressure are integrated with OpenFOAM's seulex
(linearly implicit Euler extrapolation), SIBS (extrapolation of the
semi-implicit mid-point rule, Bader and Deuflhard 1983) or an adaptive Rosenbrock method
(Rosenbrock34; Rosenbrock12, the ROS2 of Verwer et al. 1999; Rosenbrock23
and rodas23, the ROS3 and RODAS3 of Sandu et al. 1997; rodas34, the RODAS of
Hairer and Wanner; EulerSI), with OpenFOAM's analytic Jacobian (the temperature column by
central differences) and constant-pressure temperature equation. One GPU
thread integrates one cell, its work arrays (two Jacobian-sized matrices
for 53 species, about 50 kB) in a global scratch buffer, interleaved for
coalesced access. seulex follows the OpenFOAM version of the case: OpenFOAM
14 bounds its first error norm and its error history from below where the
other versions bound them from above, so with loose tolerances it takes
different steps. A cell whose integration diverges (a singular matrix or no
finite temperature) stops the run with an error, as in OpenFOAM.

The explicit solvers (`Euler`, `Trapezoid`, `RKCK45`, `RKF45`, `RKDP45`) take
the same steps as OpenFOAM's, but chemistry is usually too stiff for them:
they run at their stability limit, need many more steps and amplify round-off.
`Euler` and `EulerSI` also take the whole increment as their error, so with the
default tolerances both codes stop at `maxSteps`. seulex is the usual choice.

OpenFOAM traps floating point exceptions by default, so it stops where a
result becomes NaN or infinite. Every VelaCFD solver does the same when the
residual of a linear solve, the Courant number of a compressible solver or a
temperature is not finite. `FOAM_SIGFPE=false`, which turns the trap of
OpenFOAM v1912 to v2606 off, turns this off too. Input at which OpenFOAM
stops is an error as well: mass fractions whose sum is zero, janaf
temperature ranges out of order, zero Troe temperatures or ISAT settings,
and, in OpenFOAM 13 and 14 cases, a reaction that does not conserve mass.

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

## TDAC (mechanism reduction)

`chemistryType { solver ode; method TDAC; }` with `reduction { method DAC; }` or `reduction { method DRG; }`, `PFA`, `EFA` or `DRGEP` (or reduction off) runs
as in v1912: each cell integrates only the species and reactions the search
from the `initialSet` keeps. DAC follows the largest product of coupling
coefficients along a path; DRG, the directed relation graph of Lu and Law
(Proc. Combust. Inst. 30, 2005, 1333-1341), follows every direct coupling of
at least `tolerance` (0.1 is a usual value; the default, 1e-4, keeps almost
everything). The other three are written from their papers too:

- `PFA`, path flux analysis (Sun, Chen, Gou and Ju, Combust. Flame 157,
  2010, 1298-1307): like DRG, with the production and the consumption fluxes
  counted separately and the paths over one specie in between added.
- `EFA`, element flux analysis (He, Androulakis and Ierapetritou, Chem. Eng.
  Sci. 65, 2010, 1173-1184): the largest fluxes of C, H, O and N atoms
  between pairs of species, until they cover `1 - tolerance` of each
  element's total. It has no `initialSet`.
- `DRGEP`, error propagation (Pepiot-Desjardins and Pitsch, Combust. Flame
  154, 2008, 67-81): DAC's search from the specie of the `initialSet` with
  the largest target coefficient and the others whose coefficient reaches
  `tolerance`.

EFA and DRGEP need the `elements` of every specie. All five keep the same
species as OpenFOAM 13 and v2412 do in every one of several hundred random gas
states per setting. The exception is what v1912 to v2606 do next with DRGEP:
they give each specie's reaction rate to the next specie in the list, so
atoms are not conserved and many runs stop. VelaCFD does not copy that and
prints a notice; its DRGEP results agree with OpenFOAM 13 and 14 only.

DAC starts from the `initialSet` with `automaticSIS off`. With `automaticSIS`
on, OpenFOAM's default, each cell picks its own starting set (`fuelSpecies`
is then required and `initialSet` is not used). It compares the progress
equivalence ratio, (2 C + H/2 - z C) / (O - z C), with `phiTol` (default: the
`tolerance`). C, H and O count the atoms of all species but CO2 and H2O, and z
is the fuel's ratio of O to C atoms. At `phiTol` or above the search starts
from CO and HO2, below it from CO2 and H2O. NO joins above `NOxThreshold`
(1800 K), and the fuel with `forceFuelInclusion on`. The starting set was the
same as OpenFOAM 13's, v1912's, v2412's and v2606's in every random gas state
compared. A fuel without carbon stops with an error; OpenFOAM divides by zero.
OpenFOAM can also crash with `forceFuelInclusion on` and CO as the fuel;
VelaCFD runs.

With reduction on, a specie without its own field file
in the start time starts inactive: it is neither solved in the species
equations nor written until the reduction of some cell first uses it, and
stays active from then on. `TabulationResults` is written at every write
time (0 added, 1 grown, 2 retrieved). The `log` files under `TDAC/` are not written (a notice says so).

`tabulation { method ISAT; active on; }` (OpenFOAM 13 and 14: a
`tabulation` dictionary with method `ISAT`) keeps an in situ adaptive table
of the chemistry, described next. `MRURetrieve on` is refused.

### The ISAT table

The table is VelaCFD's own, written from the published method (S.B. Pope,
Combust. Theory Modelling 1, 1997, 41-63), not ported from OpenFOAM. The
composition is the mass fractions, T, p and the time step, each divided by
its `scaleFactor` (`otherSpecies`, `Temperature`, `Pressure`, `deltaT`, or a
specie by name) and the `tolerance`. Each record holds the mapping over one
step, its gradient A = (I - dt J)^-1 at the end state and an ellipsoid of
accuracy. A query descends a binary tree of cutting planes to one record; a
miss is integrated and either grows that record or adds one.

- The first ellipsoid of accuracy of a record comes from the singular values
  of A, none taken smaller than 1/2 (Pope, eqs. 26-37). It grows to the
  smallest centred ellipsoid that also holds the query.
- The cutting plane between two records bisects them where the older
  record's ellipsoid is a sphere. There is no secondary search.

The paper leaves the record keeping open. The rules below were measured by
running OpenFOAM on small cases and reading the `TabulationResults` they
write (what the table did in each cell). v1912, v2412, 13 and 14 all follow
them.

- A query is retrieved within 1 + `tolerance` of the ellipsoid's radius, and
  negative mass fractions of the linear approximation are set to zero.
- v1912 and v2412: where the time step can change (`adjustTimeStep yes`, local
  time stepping), the last-listed specie is returned as the record stored it,
  without the linear correction. It is seldom seen, as that specie is usually
  the inert one.
- Growth needs the error of the mass fractions (not T, p or deltaT) within
  the tolerance. A record grows `maxGrowth` + 1 times, and is dropped at the
  end of the step that used up the last one.
- With mechanism reduction, growth is refused when more than `maxNumNewDim`
  species are kept by only one of the record's and the query's reductions, or
  dropped by both but different. When a record takes up new species, its
  ellipsoid loses the tilt towards deltaT that earlier growths gave it.
- `chPMaxLifeTime` counts time steps from a record's creation.
- A full table (`maxNLeafs`) first drops the expired and worn-out records and
  balances the tree if it is too deep; if there are none to drop it starts
  again empty.
- The tree is cleaned and checked for balance every step, whatever
  `checkEntireTreeInterval` says. It is rebuilt when deeper than
  `maxDepthFactor` log2(records) and larger than `minBalanceThreshold`, by
  inserting the records sorted along the variable of largest variance.

The table starts empty after a restart, and each processor keeps its own, as
in OpenFOAM.

Two gates compare every decision with OpenFOAM's:
`tests/combustion/isat_validation.sh` for v1912 (counterFlowFlame2D_GRI_TDAC,
the same with a small table, DLR_A_LTS on two processors and restarted) and
v2412 (DLR_A_LTS), and `tests/io/foundation_isat_validation.sh` for OpenFOAM
13 and 14. The tutorials with a table (counterFlowFlame2D_GRI_TDAC,
counterFlowFlame2DLTS_GRI_TDAC, DLR_A_LTS and SandiaD_LTS) were also compared
over 8 to 60 steps (2 for counterFlowFlame2DLTS_GRI_TDAC of v1912 and v2412,
where OpenFOAM then stops with a floating point exception), with upwind convection and a tighter ODE tolerance than the
tutorials'. The cells take the same decisions, except where OpenFOAM's own
decisions change too when its species are listed in another order (OpenFOAM
14's counterFlowFlame2D_GRI_TDAC, and v1912's on two processors). With the
tutorials' own schemes the results differ by as much as OpenFOAM's do when its
start temperature is changed by 1e-12.

Speed: all cells are looked up in the table at once, on the GPU or on all CPU
threads. The first cell without an answer at each record is then integrated,
these cells at the same time on the host's threads, and added to the table. The
cells behind it at the same record are looked up again, and so on, so every cell
gets the answer of a loop over the cells in order.
Chemistry without a table, with or without reduction, is solved in one batch.
Wall-clock seconds per time step of the whole solver on a methane
counterflow flame (GRI-Mech species subset, 36 species, the tutorials'
tolerance 3e-3, double precision, one RTX 4090 machine), over the first quarter
of the steps; one by one is `VELA_ISAT_SERIAL=1`, where a host thread looks the
cells up in turn:

| Mesh | Steps | Direct | ISAT, one by one | ISAT | DAC and ISAT, one by one | DAC and ISAT |
|---|---:|---:|---:|---:|---:|---:|
| 64 x 64 | 40 | | 0.030 | 0.022 | 0.023 | 0.017 |
| 200 x 200 | 16 | 0.357 | 0.124 | 0.037 | 0.118 | 0.032 |
| 400 x 400 | 8 | | 0.435 | 0.065 | | |

The lookups themselves take 1.2, 2.3 and 4.1 milliseconds per step on the GPU,
where one host thread needs 7, 80 and 334. Steps in
which many cells need an integration take longer, and depend on the CPU beside
the GPU.

Reduction alone takes about as long as direct chemistry at 64 x 64 (0.068 and
0.080 seconds on another RTX 4090 machine) and less than half as long at
200 x 200 (0.147 and 0.370). On four CPU cores the table makes the steps 7 to 9
times shorter than direct chemistry (64 x 64, 12 steps).

The table trades accuracy for that speed. At 64 x 64 the temperature after 40
steps is up to 320 K from the run without a table, where a cell ignites at
another step; OpenFOAM 13's own table is off by the same amount. Lower
`tolerance` where ignition timing matters.

## Not yet supported

Refused by name until implemented: other reaction rates (SRI fall-off,
chemically activated, Landau-Teller, Janev, ...), the other ODE solvers
(EulerSI, Trapezoid, RKF45, SIBS, ...), the other combustion models
(FSD outside fireFoam, zoneCombustion, ...), and `ddt(psi,p)` schemes other than Euler.

## Validation

`tests/combustion/single_step_validation.sh` compares the single-step
models with stored fields of OpenFOAM v1912, v2412, 13 and 14 on a small
methane flame: explicit and semi-implicit rates, local time stepping, two
outer correctors, both energies and buoyancy. All agree to 1e-9 or better.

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
- the chemistry case as rhoReactingFoam (`heRhoThermo`), to 0.1 s, at
  1e-7 (in practice about 5e-9);
- the GRI-Mech 3.0 tutorial counterFlowFlame2D_GRI (53 species, 325
  reactions) with upwind species, 20 steps of 1e-6 s with its seulex
  solver, 10 with Rosenbrock34 and 5 with each other Rosenbrock and rodas
  solver (relTol 1e-4), 20 with DAC and 10 with DRG reduction (tolerance 0.1
  and 0.4; the same species kept), at 1e-9 (in practice about 1e-11). Radicals that stay below about 1e-20 are not compared:
  the ODE solvers' absolute tolerance is 1e-12 kmol/m^3;
- the upwind case with RAS kEpsilon, to 1 ms, at 1e-8;
- that case with the chemistry and PaSR, EDC v2005 or EDC v2016, to
  20 ms, at 1e-7 (in practice about 1e-9), kappa included;
- the local time stepping tutorial counterFlowFlame2DLTS (reactingFoam,
  rhoReactingFoam and rhoReactingBuoyantFoam, and reactingFoam with
  alphaY, Yref, smoothing, damping and maxIntegrationTime) and
  reactingParcelFoam's counterFlowFlame2DLTS, 40 iterations with upwind
  species, at 1e-6 (in practice about 1e-8), rDeltaT and the logged flow
  and overall time scales included. With the tutorials' limitedLinear
  species scheme and large time steps the multivariate limiter is decided
  by species at solver-noise level far from the flame, so the two codes
  part at about 1e-2 from the second step (without local time stepping
  too).
- the RAS tutorial SandiaD_LTS as its test run (GRI-Mech species, EDC with
  the chemistry off, the radiation fvOption with P1 and
  greyMeanAbsorptionEmission), five Euler steps of 1e-6 s instead of
  localEuler, at 1e-7 (in practice about 5e-9; the limitedLinear schemes
  are kept), G, a and kappa included.

Each comparison has a must-fail control (the molecular weight of CH4
changed by 0.1%), and a determinism gate requires identical bytes from
two runs and different bytes after a one-ULP change.
