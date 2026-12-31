# What stays stable

From 1.0 on, the parts of VelaCFD marked **stable** below keep working
across 1.x releases. A stable command keeps its name and options, and a
stable setting keeps its meaning. A case that runs on one 1.x release runs
the same way on the next, except where a fix brings an answer closer to
OpenFOAM's. **Experimental** parts can change or go away in any release.
**Debug** settings are for developers and validation only: don't rely on
them.

Until 1.0, this page shows what is planned to be stable.

## Stable

- **Case files.** VelaCFD reads cases written for OpenFOAM v1912, v2412,
  v2606 and the Foundation's v11 to v14, and follows that version's
  formulas ([openfoam-versions.md](openfoam-versions.md)). The case files
  themselves are the interface, so their meaning is set by OpenFOAM.
- **Output.** Time directories, `postProcessing/` files and logs are
  written as the case's OpenFOAM version writes them.
- **Refusals and notices.** A setting that would change the answer is
  refused by name. Anything ignored or approximated is reported as a
  notice. That behaviour is stable, while the list of refused settings
  keeps getting shorter.
- **The `vela` command** and its options: `-case`, `-parallel`,
  `-notices all`, `-strict`, `-postProcess` (with `-func`, `-funcs`,
  `-dict`, `-time`, `-latestTime`, `-noZero`), `-solver`, `-fileHandler`,
  `-world`, `-cloud`, `-help` and `-version`.
- **Utilities.** `vela <utility>` for the OpenFOAM utilities listed in
  [utilities.md](utilities.md), with OpenFOAM's names and options.
- **Environment variables** ([environment.md](environment.md) gives each
  one's values and default; a value of the wrong form stops the run):
  - `VELA_OPENFOAM_DIALECT` chooses the OpenFOAM version when a case doesn't say.
  - `VELA_ALLOW_SYSTEM_OPERATIONS` allows `#codeStream` and coded entries ([coded.md](coded.md)).
  - `VELA_SOLVER_SELECTION` sets solver selection (`auto` or `exact`, [numerics.md](numerics.md)).
  - `VELA_PROFILE` gives timing output; the format of that output may change.
  - `FOAM_SIGFPE`, OpenFOAM's own: `false` goes on after a NaN or an infinity instead of stopping.
  - `VELA_CUDA_AWARE_MPI` and `VELA_NCCL` cover multi-GPU transport ([parallel.md](parallel.md)).
- **Packages.** The Ubuntu packages, container images and Windows zip
  install a `vela` command ([install.md](install.md)).

## Experimental

- **Early support for OpenFOAM 14 and v2606**, which still has more gaps
  than v2412 and OpenFOAM 13.
- **VelaCFD's own meshers:** `vela polyHexcoreMesh`
  ([poly-hexcore-guide.md](poly-hexcore-guide.md)), `delaunayMesh` and
  `surfaceWrap` ([meshing.md](meshing.md)).
- **`vela ensemble`** ([ensemble.md](ensemble.md)).
- **Linear-solver and GPU tuning variables.** Each is listed in
  [environment.md](environment.md), with details in
  [numerics.md](numerics.md) or [parallel.md](parallel.md), and VelaCFD
  picks a value automatically when it isn't set. They can be renamed, or
  removed once the automatic choice covers them:
  - The `VELA_GAMG_*`, `VELA_PCG_*`, `VELA_AUTO_PCG_GAMG_MIN_CELLS`,
    `VELA_KRYLOV_ACCELERATION`, `VELA_NATURAL_DIC*`, `VELA_BLOCK_DIC` and
    `VELA_DIC_SEQUENTIAL_FALLBACK` families.
  - `VELA_AUTO_GRAPH*`, `VELA_HALO_*`, `VELA_GATHER_SOLVE_CELLS`,
    `VELA_OMP_WAIT`, `VELA_HOST_SCOPE_LAZY`, `VELA_MALLOC_TUNE`,
    `VELA_PBICGSTAB_DEVICE`, `VELA_CHEM_*`, `VELA_OVERSET_BATCH`,
    `VELA_GS_PERMUTE_CELLS`, `VELA_HOST_GEOMETRY`, `VELA_CODED_CXX` and
    `VELA_PHC_TIMING`.

## Validation only

These repeat known OpenFOAM defects or older rules so that the CI gates can
compare with a particular OpenFOAM build. Leave them unset:

- `VELA_EMULATE_V1912_ALIASING`, `VELA_V1912_FORMS`
- `VELA_PROCESSOR_V1912`, `VELA_SST_PROCESSOR_V1912`, `VELA_FOUNDATION_CN_V1912`
- `VELA_PARALLEL_CELL_VALUE_CORRECTION`, `VELA_MULES_PROCESSOR_MIRROR`
- `VELA_OVERSET_PROCESSOR_FRESH`, `VELA_PROCESSOR_HOLD`, `VELA_STITCH_RENUMBERS_ALWAYS`
- `VELA_NCC_GHOST_FACTOR`, `VELA_HOST_SCOPE`
- `VELA_ISAT_SERIAL` (looks cells up in the chemistry table one by one)

## Debug

`VELA_*_DEBUG*`, `VELA_WRAP_*`, `VELA_DM_*`, `VELA_PHC_SKEWDBG`,
`VELA_POISON_ALLOC`, `VELA_DEBUG_WAVES`, `VELA_DEVICE_CHECK`,
`VELA_DEVICE_CHECK_LOG`, `VELA_HOST_SCOPE_REPORT` and `VELA_ZONE_DEBUG`
print or dump internals. They can change at any time.

## Internal

`VELA_OMP_WAIT_SET` is set by VelaCFD itself when it restarts a CPU run
with different OpenMP wait settings. Don't set it.

## Keeping this page current

A new environment variable, `vela` option or utility goes on this page
in the same PR, under the section it belongs to.
