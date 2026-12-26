# Running OpenFOAM tutorial scripts unchanged

OpenFOAM tutorials come with shell scripts (`Allrun`, `Allclean`,
`Allrun.pre`, ...) that call OpenFOAM's executables by name (`blockMesh`,
`icoFoam`, `foamRun`, ...) and source OpenFOAM's tutorial shell functions:

```sh
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions
runApplication blockMesh
runApplication $(getApplication)
```

VelaCFD ships its own environment for these scripts, so they run as they
are, with VelaCFD and no OpenFOAM installation:

```bash
source <prefix>/share/velacfd/openfoam-env/etc/bashrc   # e.g. /usr/share/velacfd/...
cd my-copy-of-a-tutorial
./Allrun
./Allclean
```

From a build tree (no install), name the executable:

```bash
VELA_BIN=$PWD/build/vela source share/openfoam-env/etc/bashrc
```

Everything in it is VelaCFD's own: the functions and scripts are written
for VelaCFD with OpenFOAM's names, options and log files, not copied from
OpenFOAM.

## What it provides

**Commands with OpenFOAM's names.** One command per OpenFOAM application
and utility that VelaCFD runs (`vela -listCommands` lists them):
`icoFoam` runs `vela -solver icoFoam`, `blockMesh` runs `vela blockMesh`,
and the OpenFOAM Foundation `foamRun` and `foamMultiRun` run the case's
solver. They are made the first time the file is sourced, in
`${XDG_CACHE_HOME:-~/.cache}/velacfd/openfoam-env/<version>`
(`VELA_SHIM_DIR` sets another directory), and made again for another
`vela`. A command VelaCFD does not have is not shadowed: the script then
fails with "command not found" (or runs an OpenFOAM installation's, if
one is on `PATH`).

**`bin/tools/RunFunctions`** (both OpenFOAM lines):

| Function | What it does |
|---|---|
| `runApplication [-s <suffix>] [-a] [-o] [-decomposeParDict <d>] <app> [args]` | runs `<app>` with its output in `log.<app>[.<suffix>]`; when that log exists the step has run and is not run again (`-a` appends, `-o` overwrites) |
| `runParallel [-s] [-a] [-o] [-np <n>] [-decomposeParDict <d>] <app> [args]` | the same with `mpirun -np <n> <app> -parallel` (`<n>` from `numberOfSubdomains`; `VELA_MPIRUN` sets the launcher, default `mpirun`, `--oversubscribe` with Open MPI) |
| `getApplication` | `application` of `system/controlDict`; for OpenFOAM Foundation cases without one, `foamRun` (a `solver` entry) or `foamMultiRun` (`regionSolvers`) |
| `getSolver`, `getNumberOfProcessors [dict]`, `getNumberOfPatchFaces <patch> [region]` | the solver module, the number of subdomains, a patch's face count |
| `restore0Dir [-processor]` | `0/` from `0.orig/` (in every processor directory with `-processor`) |
| `remove0DirFields [-region <r>] [--] <fields>` | delete those fields from `0/[<r>]` and every `processor*/0/[<r>]` (v2606 tutorials) |
| `cloneCase`, `cloneParallelCase`, `cloneMesh` | copy a case's set-up, with its processor directories, or its mesh (fails when the source has none) |
| `isTest`, `notTest`, `isParallel`, `isTrue` | argument and switch tests |
| `canCompile` | true: VelaCFD evaluates `#calc`, `#eval` and coded entries itself or refuses what it cannot run |
| `compileApplication` | fails: VelaCFD cannot build OpenFOAM source code (`wmake`) |

**`bin/tools/CleanFunctions`**: `cleanCase`, `cleanCase0`, `cleanVoFCase`,
`cleanTimeDirectories`, `cleanPolyMesh`, `cleanFaMesh`,
`cleanSnappyFiles`, `cleanExplicitFeatures`, `cleanPostProcessing`,
`cleanDynamicCode`, `cleanOptimisation`, `cleanAdiosOutput`,
`cleanAuxiliary`, `cleanSamples`, `cleanUcomponents`, `cleanApplication`,
`removeCase`: they remove what running a case writes and keep what it was
set up with.

**Scripts** (`bin/`):

| Script | What it does |
|---|---|
| `foamRunTutorials [-skipFirst] [-test]` | a directory's `Allrun`, else its case when it has `system/` (blockMesh, then the application), else each subdirectory |
| `foamCleanTutorials [-self]` | a directory's `Allclean`, else `cleanCase`, else each subdirectory |
| `foamCleanCase`, `foamCleanPolyMesh [-region <r>]` | `cleanCase`; a generated mesh |
| `foamLog <log>` | the log's time history in `logs/`: `<field>_<k>` initial residuals (k-th solve in a step), `<field>FinalRes_<k>`, `<field>Iters_<k>`, Courant numbers, continuity errors, execution and clock time, as `time value` lines |
| `foamSequenceVTKFiles [-dir] [-out] [-vtk\|-vtp\|-vtu]` | links `sequencedVTK/<name>.0000.vtk`, ... to VTK files written per time, for ParaView |
| `paraFoam [-touch]` | writes `<case>.foam`; starts ParaView when `paraview` is on `PATH`, else says so and returns success |
| `wmake`, `wclean` | say that VelaCFD cannot build OpenFOAM source code, and fail (the script's later steps go on) |

`foamMergeCase` and `foamUnMergeCase` (OpenFOAM Foundation tutorials
that build a case from another) are `vela` utilities: `foamMergeCase
<source> [<variant> ...]` copies the source case into the current
directory (its `<name>.orig` fields as `<name>`), copies each variant's
files, and merges each `<name>.orig` of a variant and then of the current
case into `<name>` (sub-dictionaries merged, other entries replaced,
`~<entry>` removes one); `foamUnMergeCase` removes the files it wrote
(listed in `.foamMergeCase`).

## Environment variables it sets

`WM_PROJECT=OpenFOAM`, `WM_PROJECT_DIR` (this environment, so that
`$WM_PROJECT_DIR/bin/tools/RunFunctions` resolves), `FOAM_ETC`,
`VELA_OPENFOAM_ENV`, `VELA_BIN`, and `PATH` (the scripts, then the
commands). `FOAM_TUTORIALS` is kept as you set it: some tutorials copy
files from other tutorials, and VelaCFD ships no tutorials.

## Not provided

Tools outside OpenFOAM that some scripts use (`gnuplot`, `paste`,
`mktemp`, ParaView) come from the system. Tutorials that compile their own
applications (`wmake`) cannot run those steps.
