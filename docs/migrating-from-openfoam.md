# Migrating from OpenFOAM

VelaCFD runs OpenFOAM cases as they are: the same `constant/`, `system/`
and time directories, the same dictionaries, and output that OpenFOAM,
`reconstructPar` and ParaView read. Most cases need no edits. This page
says what carries over, what to check, and what happens when a case uses
something VelaCFD does not support yet.

For the full list of what is supported (applications, utilities, boundary
conditions, turbulence models, fvOptions, function objects, schemes and
linear solvers), see the generated [supported-features matrix](features.md).
For the authoritative list of the build you have, run `vela -help`.

## Quick start

```bash
cd path/to/your/case          # an OpenFOAM case, meshed
vela                          # same as: vela -case .
```

`vela` reads `application` in `system/controlDict` (for example
`simpleFoam`) and runs VelaCFD's equivalent on the GPU (or on the CPU with
a CPU build). To run a case as a different application, pass
`-solver <name>`, as you would call another OpenFOAM executable.

Tutorial scripts (`Allrun`, `Allclean`) can run unchanged with VelaCFD's
OpenFOAM run environment: `source <prefix>/share/velacfd/openfoam-env/etc/bashrc`
puts commands with OpenFOAM's names and VelaCFD's own `RunFunctions` on
the path (see [Running OpenFOAM tutorial scripts unchanged](openfoam-env.md)).
Without it, a typical tutorial `Allrun` becomes:

| OpenFOAM | VelaCFD |
|---|---|
| `blockMesh` | `vela blockMesh` (or keep OpenFOAM's) |
| `setFields` | `vela setFields` |
| `decomposePar` | `vela decomposePar` |
| `mpirun -np 4 simpleFoam -parallel` | `mpirun -np 4 vela -parallel` |
| `reconstructPar` | `vela reconstructPar` |
| `foamListRegions solid` | `vela foamListRegions solid` |
| `cp -r 0.orig 0` (`restore0Dir`) | `cp -r 0.orig 0` |
| `simpleFoam -postProcess -func yPlus` | `vela -postProcess -func yPlus` |
| `postProcess -func 'mag(U)' -latestTime` | `vela -postProcess -func 'mag(U)' -latestTime` |

`mpirun` comes from your MPI installation (`sudo apt install openmpi-bin` on
Ubuntu), not from the VelaCFD package.

The tutorial cases themselves come with OpenFOAM. Without an OpenFOAM
installation, download them from OpenFOAM's source tree (for v2412, the
`tutorials` folder of https://develop.openfoam.com/Development/openfoam,
tag `OpenFOAM-v2412`; for OpenFOAM 13, https://github.com/OpenFOAM/OpenFOAM-13)
and copy the case directory you want.

Mixing is fine: VelaCFD reads meshes and fields written by OpenFOAM's
utilities, and OpenFOAM reads what VelaCFD writes. You can mesh with
OpenFOAM's `snappyHexMesh`, solve with `vela`, and post-process with
OpenFOAM or ParaView. The [utilities table](features.md#utilities) lists
the utilities `vela` provides itself, so many workflows need no OpenFOAM
installation at all.

## What carries over unchanged

- **Case layout.** `constant/polyMesh`, the initial time directory,
  `system/controlDict`, `fvSchemes`, `fvSolution`, `decomposeParDict`,
  `setFieldsDict`, `topoSetDict` and the other utility dictionaries, and
  multi-region cases (`constant/<region>/`, `system/<region>/`).
- **Both OpenFOAM dialects' file names.** `transportProperties` or
  `physicalProperties`, `turbulenceProperties` or `momentumTransport`
  (laminar when absent), `thermophysicalProperties`, `fvOptions`.
- **Dictionary syntax.** Macros with both the openfoam.com and the
  openfoam.org `$` scoping rules, `#include`, `#includeEtc`,
  `#includeEtc "caseDicts/..."` defaults, `#eval`, `#remove`, regular
  expression keys, `uniform`/`nonuniform List<...>` fields, ASCII and
  binary, compressed or not. `#includeFunc` is reported and skipped;
  `#calc` and `#codeStream` are refused, because they need OpenFOAM's
  compiler wrappers (see Coded conditions below for what does compile).
- **Output.** Time directories in OpenFOAM format (`writeFormat`,
  `writePrecision`, `writeCompression`, `purgeWrite` as set in
  `controlDict`), `postProcessing/` tables with OpenFOAM's file names and
  columns, and a `<case>.foam` stub so ParaView opens the case directly.
  OpenFOAM can restart from VelaCFD's time directories and the other way
  round.
- **Logs.** Residuals are normalised as OpenFOAM normalises them, so
  `residualControl` tolerances and convergence criteria keep their meaning,
  and the log prints the same `Solving for Ux, Initial residual = ...`
  lines that `foamLog` and plotting scripts expect.

## What happens with unsupported settings

VelaCFD never skips a setting silently. Every setting it does not apply
exactly as OpenFOAM would is reported on standard error as a notice:

```
--> VelaCFD notice [ignored] system/controlDict: functions/streamlines: function object type streamLine is not implemented and is not run (implemented: forceCoeffs, forces, ...)
--> VelaCFD notice [unread] system/fvSolution: SIMPLE/nNonOrthogonalCorrector: this keyword was not used; did you mean nNonOrthogonalCorrectors?
```

| Kind | Meaning | What to do |
|---|---|---|
| `ignored` | read, but has no effect (for example `libs`, a function object type not implemented yet) | check the result does not depend on it |
| `approximated` | applied with a documented deviation (for example `PBiCG` run as `PBiCGStab`) | usually nothing; the deviation is in the docs of that feature |
| `defaulted` | absent, so the default was used (shown with `-notices all`) | nothing |
| `unread` | in a case file but never read by anything: usually a misspelt keyword | fix the spelling; a "did you mean" hint is given when one fits |

Anything that would give a **different answer** if skipped stops the run
before the first iteration with a named error and exit code 2, for
example:

```
unsupported [application]: XYZFoam is not supported yet. Supported: ... (see vela -help)
unsupported [fvOptions]: option type ... is not implemented
unsupported [dynamicMesh]: ...
```

The bracket names the category: `application`, `fvOptions`, `fvModels`
(OpenFOAM.org `fvModels`/`fvConstraints` files), `MRF`, `dynamicMesh`,
`parallel`, `decomposedCase`, `foundationDialect` (OpenFOAM.org `foamRun`
and `foamMultiRun` cases), `coded`, a coupled patch type, and the errors for
unknown boundary conditions, schemes and models, which list the supported
alternatives. The [matrix](features.md) shows what each category supports
today; the [roadmap](roadmap.md) shows what is planned.

For scripts and CI, `-strict` also stops on every `ignored` notice and on
`unread` keywords, so a case runs only when every setting it contains is
applied:

```bash
vela -case mycase -strict || echo "the case uses something VelaCFD does not apply"
```

`-notices all` lists every notice, including defaulted settings and
entries that the run does not use (schemes for fields it does not solve,
coefficient dictionaries of other models), which are otherwise only
counted.

## Parallel runs

```bash
vela decomposePar          # or OpenFOAM's decomposePar
mpirun -np 4 vela -parallel
vela reconstructPar        # or OpenFOAM's reconstructPar
```

Decomposed cases are the same as OpenFOAM's (`processor*/` directories),
so you can decompose with either code and reconstruct with either code.
Each MPI rank uses one GPU (`localRank % nGPUs` on each node), so start as
many ranks per node as the node has GPUs: one GPU usually replaces many
CPU cores, so a case that ran on 64 cores may need only 1 to 4 GPUs. See
[parallel.md](parallel.md).

## Function objects and post-processing

The `functions` dictionary of `controlDict` runs as in OpenFOAM, and
writes to `postProcessing/<name>/<time>/` with OpenFOAM's file names and
columns, so existing plotting scripts keep working. Function object types
that are not implemented yet are reported as `ignored` and do not stop the
run, since they do not change the solution. The implemented types are in
the [matrix](features.md#function-objects) and described in
[function-objects.md](function-objects.md).

`vela -postProcess` runs function objects on existing time directories
without solving, with `-func`, `-funcs`, `-time`, `-latestTime` and
`-noZero` as in OpenFOAM.

## Coded conditions

`codedFixedValue`, `codedMixed` and the coded fvOptions compile at the
start of the run with the system C++ compiler (`VELA_CODED_CXX`, else
`CXX`, else `c++`). The code is written against VelaCFD's small interface
(`vela_coded_api.H`) rather than OpenFOAM's classes, so code that calls
OpenFOAM's API needs porting; simple expressions of the patch coordinates
and time usually port line for line. See [coded.md](coded.md).
`VELA_ALLOW_SYSTEM_OPERATIONS=0` refuses coded cases, like OpenFOAM's
`allowSystemOperations`.

## Numerical differences to expect

VelaCFD's validation gates run each supported application and OpenFOAM
v1912 on the same cases in CI and compare the fields (the gates are linked
from the [applications table](features.md#applications)). Results agree to
the tolerances the gates state, but they are not bit-identical, because:

- Linear solvers are the GPU equivalents of OpenFOAM's: `PBiCG` runs as
  `PBiCGStab` only across cyclic or processor interfaces, `PPCG` as `PCG`,
  and `DIC`/`DILU` preconditioners and
  Gauss-Seidel smoothers use a multicolour ordering, so iteration counts
  differ slightly. GAMG uses its own agglomeration. Converged solutions
  agree; residual histories are close but not identical. See
  [numerics.md](numerics.md).
- Sums run in a different order on the GPU, so round-off differs at the
  level of the solver tolerances.
- A single-precision build (`VELA_SINGLE_PRECISION=ON`) is faster but
  less accurate; use the default double precision to compare with
  OpenFOAM.

## Performance expectations

The GPU pays off on large meshes: on a 1M-cell steady case an A100 runs
about 18 times faster than one OpenFOAM core ([details](solvers.md#performance)).
Meshes below roughly 100k cells are limited by kernel launch overhead, so
a GPU gains little over a few CPU cores there.

## Migration checklist

1. Install VelaCFD ([install.md](install.md); building from source is in
   the [README](../README.md#building)) and check that `vela -help` lists
   your case's application.
2. Look up your boundary conditions, turbulence model, fvOptions and
   function objects in the [matrix](features.md).
3. Run `vela -case mycase -notices all` for a few iterations and read the
   notices; fix `unread` keywords, and check that `ignored` ones do not
   matter for your result.
4. Compare a short run with OpenFOAM's on the same case (forces, probes or
   a field difference in ParaView) before switching production runs.
5. Use `-strict` in scripts, so a later edit that adds an unsupported
   setting stops the run instead of producing a notice nobody reads.
6. If something you need is refused, open an issue with the `unsupported
   [...]` line: the refusals are how the roadmap is prioritised.
