# Single-cell chemistry: chemFoam

`vela` runs a case whose `application` is `chemFoam` with the solver of
OpenFOAM v1912's chemFoam: the chemistry of one homogeneous cell, at
constant pressure or constant volume, for checking a mechanism or comparing
with other chemistry codes (ignition delays, equilibrium temperatures).

The case has no mesh. As v1912, the solver builds one unit-cube cell whose
six faces form the empty patch `boundary`; the `0` directory may be empty.

## constant/initialConditions

| Entry | Meaning |
|---|---|
| `constantProperty` | `pressure` or `volume` |
| `fractionBasis` | `mole` or `mass` |
| `fractions` | the initial mole or mass fraction of each named specie (others 0), normalised to sum 1 |
| `p` | initial pressure [Pa] |
| `T` | initial temperature [K] |

## Thermophysical model and chemistry

`thermophysicalProperties` must select `hePsiThermo`, `reactingMixture`,
`janaf`, `perfectGas` and `sensibleEnthalpy` (the chemFoam tutorials'
choice); the species and reactions are read as for reactingFoam (see
[combustion.md](combustion.md#chemistry)). `constant/chemistryProperties`
takes the same chemistry solvers as reactingFoam (`EulerImplicit`, `ode`
with `seulex` or `Rosenbrock34`) and the same reaction types.

The v1912 tutorials point `thermophysicalProperties` at CHEMKIN files
(`CHEMKINFile`, `CHEMKINThermoFile`, `CHEMKINTransportFile`, optional
`newFormat` and `imbalanceTolerance`), which OpenFOAM reads with its
default `chemkinReader`. `vela` reads them the same way (the files are
converted in memory as `vela chemkinToFoam` converts them, at full
precision, so the values are those OpenFOAM's reader holds). They can also
be converted once, with `vela chemkinToFoam` or OpenFOAM's `chemkinToFoam`,
and read with `foamChemistryReader`:

```sh
vela chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo
```

```
chemistryReader         foamChemistryReader;
foamChemistryFile       "<constant>/reactions";
foamChemistryThermoFile "<constant>/thermo";
```

Without that, `vela` refuses the case and says so.

## Algorithm

At start the composition and `h0`, the mixture's sensible enthalpy at
`(p, T)`, are set, with `u0 = h0 - p/rho0`. Each time step, as v1912:

1. with `adjustTimeStep` (required in `controlDict`, as `maxDeltaT`), the
   step is the chemistry's own time step of the previous step, at most
   twice the previous step and at most `maxDeltaT`, then adjusted to land
   on write times;
2. the chemistry is integrated over the step; the heat release per unit
   mass `Qdot/rho` times the step is added to the integrated heat;
3. each specie is solved from `ddt(rho, Yi) = RR_i` (the `Yi` solver of
   `fvSolution`);
4. the enthalpy is `h0` plus the integrated heat (constant pressure) or
   `u0 + p/rho` plus the integrated heat (constant volume), and the
   temperature follows from it;
5. at constant volume, `p = rho0 R T` with the mixture's gas constant and
   `rho` is held at `rho0`.

The log has OpenFOAM's `Qdot = ..., T = ..., p = ..., <first specie> = ...`
line each step, and `chemFoam.out` the time history (time, T, p) at the
`writePrecision`. Each write time holds the mass fractions, `T`, `p`,
`rho`, `Rspecific` and `phi`; `0` gets `Ydefault`, `p` and `T`.

## Not yet supported

Refused: TDAC tabulation (ISAT; `ic8h18_TDAC` runs with tabulation
off, see [combustion.md](combustion.md)), the chemistry solvers and reaction types reactingFoam does not
take, other thermophysical models, and `-postProcess`.

## Validation

`tests/combustion/chem_validation.sh` runs the converted tutorials with
OpenFOAM v1912 and with `vela -strict` and compares the mass fractions,
`T`, `p`, `rho` and `Rspecific` at three times and the whole `chemFoam.out`
history:

- h2 (10 species, 27 reactions, seulex) at constant pressure and at constant
  volume, to 1 ms, at 1e-9 (in practice 1e-12);
- h2 with Rosenbrock34 and mass fractions, at 1e-9 (in practice 1e-11);
- h2 with EulerImplicit and a fixed step from 1100 K, at 1e-7 (in practice
  1e-9: EulerImplicit amplifies round-off at ignition more than the ODE
  solvers);
- gri (GRI-Mech 3.0, 53 species, 325 reactions), the tutorial's 70 ms
  through ignition, at 1e-7 (the fields agree to about 1e-13, the time
  history to 7e-9 at ignition).

A specie whose mass fraction is below 1e-12 at a compared time is not
compared there: it is below the ODE absolute tolerance, so both codes
carry integration noise in it.

Each comparison has a must-fail control (initial T raised by 0.01 K), and
h2 a determinism gate (identical bytes from two runs; one ULP of initial T
changes them).
