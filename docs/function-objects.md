# Function objects

`velaSimple` and `velaPimple` run the function objects of the controlDict
`functions` dictionary, as OpenFOAM does, and write the same files:
tables in `postProcessing/<name>/<startTime>/<file>.dat` and fields in the
time directories. Existing OpenFOAM post-processing scripts and plots work
on VelaCFD output unchanged.

```c++
functions
{
    forces1
    {
        type            forces;
        libs            ("libforces.so");   // accepted and ignored
        patches         (wing);             // names, regular expressions or groups
        rho             rhoInf;
        rhoInf          1.225;
        CofR            (0 0 0);
    }
}
```

The function objects run after every completed time step, after the
solver's own field write, which is when OpenFOAM runs them. In a SIMPLE run
that converges, the convergence write comes first, so `writeTime`
function objects also write at the converged iteration. Evaluation stays on
the GPU; only the reduced numbers (force sums, minima, maxima) are copied
to the host.

| Type | Output | Notes |
|---|---|---|
| `forces` | `force.dat`, `moment.dat` | pressure, viscous and total force and moment (about `CofR`) |
| `forceCoeffs` | `coefficient.dat` | Cd, Cs, Cl, CmRoll, CmPitch, CmYaw and the front/rear split |
| `scalarTransport` | the scalar field (default `s`) | passive scalar carried by `phi` |
| `solverInfo` | `solverInfo.dat` | solver, initial and final residual, iterations, convergence per field |
| `residuals` | `residuals.dat` | initial residual per field component (OpenFOAM.org layout) |
| `yPlus` | `yPlus` field, `yPlus.dat` | min, max and mean y+ per wall patch |
| `wallShearStress` | `wallShearStress` field, `wallShearStress.dat` | min and max per patch |

Common controls: `enabled`, `log`, `executeControl`/`executeInterval`,
`writeControl`/`writeInterval` (`timeStep`, `writeTime`, `runTime`,
`adjustableRunTime`, `clockTime`, `cpuTime`, `onEnd`, `none`; the old
`outputControl`/`outputInterval` names are accepted), `timeStart`,
`timeEnd`. Numbers are written with the controlDict `writePrecision`,
columns padded to `writePrecision + 8` characters, as OpenFOAM. If a table
already exists (a rerun from the same start time), the new one is written
as `<file>_<time>.dat`.

A function object type that VelaCFD does not implement is skipped and
reported as an `ignored` notice (an error with `-strict`); keywords of the
implemented ones that VelaCFD does not know are reported as `unread`, like
any other case setting ([notices](solvers.md#notices-and-refusals)).
`libs` is accepted, `region` must be the default region, and options that
would change the computed numbers (`porosity`, `directForceDensity`, force
bins, scalarTransport `fvOptions`) stop the run with a named `unsupported
[...]` error. `#includeFunc` entries are still ignored with a warning.

## forces and forceCoeffs

For the incompressible solvers the pressure is kinematic, so both need
`rho rhoInf;` and `rhoInf`:

- pressure force: sum over the patch faces of (rhoInf p - pRef) Sf
  (`pRef` in pressure units, default 0);
- viscous force: sum of Sf & (-rhoInf nuEff dev(twoSymm(grad(U)))), with
  the boundary gradient of U (normal component from the patch snGrad);
- moments: sum of (Cf - CofR) x f. `CofR` may also be given as `origin` or
  `coordinateSystem { origin ...; }`.

`forceCoeffs` adds `magUInf`, `lRef`, `Aref`, `dragDir` and `liftDir`.
As in OpenFOAM v1912, the axes are roll = `dragDir`, yaw = `liftDir` and
pitch = side = `liftDir` x `dragDir` (an explicit `pitchAxis` is not used),
the coefficients are the force components over 0.5 rhoInf magUInf^2 Aref
(moments also over `lRef`), and Cd(f) = Cd/2 + CmRoll, Cs(f) = Cs/2 +
CmYaw, Cl(f) = Cl/2 + CmPitch (r with a minus sign). Both write their
tables every time they execute, whatever the write control (OpenFOAM v1912
behaviour). Not supported: `porosity`, `directForceDensity`, force bins
(`binData` with `nBin` > 1); they stop the run with an error. `writeFields
yes` is reported as ignored.

## scalarTransport

Solves ddt(s) + div(phi, s) - laplacian(D, s) = 0 after each time step
(`nCorr` + 1 times, default `nCorr 0`), with `D` constant when given, else
D = `alphaD` nu + `alphaDt` nut (defaults 1). The field is read from the
start time (it must exist) and written with the solver's fields; since the
solver writes before function objects run, the written field is the one
from the previous time step, as in OpenFOAM. Schemes are
`div(phi,<schemesField>)`, `laplacian(D<field>,<schemesField>)` and
`ddt(<schemesField>)`; the solver is `fvSolution/solvers/<schemesField>`,
and `relaxationFactors/equations/<schemesField>` relaxes the equation.
`resetOnStartUp` is honoured. `fvOptions` sources are not supported yet.

## solverInfo and residuals

Both report the first solve of each listed field in the time step.
`solverInfo` follows OpenFOAM v1912: columns `<f>_solver`, then
`<f>[x|y|z]_initial`, `_final`, `_iters` for each solved component, then
`<f>_converged` (always `false` for vector fields, as v1912 reports them).
OpenFOAM orders the fields by its hash table; VelaCFD sorts them, which
gives the same order for the common `(p U)` but can differ for other sets,
so read the columns by name.

## yPlus and wallShearStress

`yPlus` works on all wall patches. Where `nut` has a wall function it uses
that function's y+: Cmu^0.25 y sqrt(k)/nu for `nutkWallFunction`, y
u_tau/nu with u_tau = sqrt((nut_w + nu) |snGrad(U)|) for
`nutUBlendedWallFunction`; elsewhere (laminar runs, other nut conditions)
y sqrt(nuEff |snGrad(U)|)/nu. y is the near-wall distance used by the wall
functions. `yPlus.dat` holds the minimum, maximum and arithmetic mean per
patch.

`wallShearStress` is -(Sf/|Sf|) & devReff = nuEff (n & dev(twoSymm(grad(U))))
on the wall patches, or on `patches` when given; `wallShearStress.dat`
holds the component-wise minimum and maximum per patch.

## Validation

`tests/functionObjects/openfoam_validation.sh` runs pitzDaily (simpleFoam,
k-epsilon, from a non-uniform start) and the lid-driven cavity (pimpleFoam,
PISO) in OpenFOAM v1912 and VelaCFD with tight linear-solver tolerances
and compares every output:

| Case | Output | Largest relative difference |
|---|---|---|
| pitzDaily | force.dat, moment.dat, coefficient.dat | 1.4e-10 |
| pitzDaily | yPlus.dat and the yPlus field | 1.1e-10 |
| pitzDaily | wallShearStress field | 2.1e-11 |
| pitzDaily | scalarTransport field (limitedLinear) | 9.7e-10 |
| pitzDaily | solverInfo initial residuals | 3.3e-10 |
| cavity | force.dat, moment.dat, coefficient.dat | 1.6e-10 |
| cavity | scalarTransport field (Euler) | 3.1e-12 |
| cavity | solverInfo initial residuals | 9e-4 (first step Uy, round-off noise in both codes; later steps about 1e-6) |

Two quirks of the Ubuntu 24.04 OpenFOAM v1912 package show up in this
comparison:

- It aborts as soon as a case has function objects (`dictionary::digest()`
  fails on its SHA1 stream). The script preloads a tiny library that
  returns a fixed digest, which is only used to detect edited function
  object dictionaries.
- Its `wallShearStress` returns a wrong y component on every second face of
  a patch: those values are not smooth along the wall, and they disagree
  with the viscous force of its own `forces` function object, while
  VelaCFD's agree with it. The script compares those faces in x and z only.
