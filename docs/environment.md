# Environment variables

VelaCFD reads a few `VELA_*` environment variables of its own. Case files
never need them: every setting that changes an answer lives in the case,
as in OpenFOAM. The variables below either choose between documented
alternatives or tune speed without changing results.

Only the first table is stable: those names and values keep working
through 1.x ([stability.md](stability.md)). The tuning variables are
experimental and can be renamed or removed once the automatic choice
covers them.

Where a variable and an entry in the case set the same thing, the case
wins: the variable only fills in what the case leaves out, and a notice says
when it was not applied.

An unset or empty variable takes its default. Any other value must have
the form shown: a switch is `0` or `1` (`off`/`on`, `no`/`yes` and
`false`/`true` also work), a count is a whole number. A value of the wrong
form stops the run with an error that names the variable. It is never read
as 0 or as off.

## Stable

| Variable | Values (default) | What it does |
|---|---|---|
| `VELA_OPENFOAM_DIALECT` | `v1912`, `v2412` (from the case) | Follow this OpenFOAM version's rules when the case doesn't say which it was written for ([openfoam-versions.md](openfoam-versions.md)). |
| `VELA_ALLOW_SYSTEM_OPERATIONS` | switch (`1`) | `0` refuses `#codeStream` and coded conditions and sources, which compile and run code from the case ([coded.md](coded.md)). |
| `VELA_SOLVER_SELECTION` | `auto`, `exact` (`auto`) | `exact` runs every linear solver as written in `fvSolution`; `auto` lets large systems use faster equivalents ([numerics.md](numerics.md)). An `fvSolution` `solverSelection` entry wins. |
| `VELA_PROFILE` | `0`, `1`, `2`, `3` (`0`) | Timing output: `1` per stage, `2` also per kernel, `3` also without launch graphs. The output's format can change. |
| `VELA_CUDA_AWARE_MPI` | switch (detected) | Whether MPI can read GPU memory directly in decomposed GPU runs ([parallel.md](parallel.md)). |
| `VELA_NCCL` | switch (`1`) | `0` exchanges halos over MPI instead of NCCL in decomposed GPU runs ([parallel.md](parallel.md)). |

## Linear solvers (experimental)

None of these changes what is solved. The solvers still meet the same
tolerances, though some take a different iteration path from OpenFOAM's.
[numerics.md](numerics.md) has the details and measurements.

| Variable | Values (default) | What it does |
|---|---|---|
| `VELA_KRYLOV_ACCELERATION` | switch (from `fvSolution`) | `krylovAcceleration` for every GAMG entry that doesn't set it: symmetric systems run as PCG preconditioned by GAMG. |
| `VELA_PCG_GAMG` | switch (`0`) | Give every PCG entry a GAMG preconditioner. Setting it to either value also stops `solverSelection auto` from making that swap itself. |
| `VELA_PCG_GAMG_MIN_CELLS` | count (`20000`) | With `VELA_PCG_GAMG=1`, smaller systems keep their own preconditioner. |
| `VELA_AUTO_PCG_GAMG_MIN_CELLS` | count (`500000`) | `solverSelection auto`: the size from which PCG gets a GAMG preconditioner; `0` never. |
| `VELA_AUTO_KRYLOV_MIN_CELLS` | count (GPU `10000`, CPU `0`) | `solverSelection auto`: the size from which GAMG runs Krylov-accelerated; `0` never. |
| `VELA_AUTO_WEIGHTS_MIN_CELLS` | count (`2000000`) | `solverSelection auto`: the size from which GAMG agglomerates with magnitude face weights; `0` never. |
| `VELA_GAMG_FACE_WEIGHTS` | `directional`, `magnitude` (from `fvSolution`) | `faceAreaWeights` for every GAMG entry that doesn't set it. |
| `VELA_GAMG_SHARE` | switch (`1`) | `0` gives every solver its own GAMG hierarchy instead of sharing one per matrix structure. |
| `VELA_GAMG_FUSE_CELLS` | count (`1024`) | Coarse levels below this size are solved in one fused kernel; `0` off. |
| `VELA_GAMG_AGGLOMERATE_CELLS` | count (`32768`) | Decomposed runs: coarse levels below this size over all processes are gathered on one process; `0` off. |
| `VELA_GAMG_BLOCK_GS` | switch (`1`) | `0` smooths GAMG levels with multicolour Gauss-Seidel instead of blocks. |
| `VELA_GAMG_LOCAL_ORDER` | `0`, `1`, `2` (`1` on CPU, `0` on GPU) | Renumber GAMG levels for locality: `1` where the numbering scatters neighbours, `2` always. |
| `VELA_GAMG_DIC` | switch (`1` on CPU, `0` on GPU) | DIC smoothing of GAMG levels. |
| `VELA_GAMG_DIC_BLOCK` | count (`1024`) | Block size of that DIC smoothing; setting it makes the blocks independent of the thread count. |
| `VELA_GAMG_DIC_LEVELS` | count (all) | How many levels get DIC smoothing. |
| `VELA_GAMG_DIC_SHARED` | switch (`1`) | GPU: `0` sweeps from global memory instead of shared memory. |
| `VELA_GAMG_DIC_THREADS` | count (`32`) | GPU: threads per block of the shared-memory DIC sweep (rounded to a multiple of 32). |
| `VELA_NATURAL_DIC` | switch (by size) | CPU: `1` uses OpenFOAM's natural cell order for DIC/DILU and Gauss-Seidel at every size, `0` never. |
| `VELA_NATURAL_DIC_CELLS` | count (`25000`) | CPU: below this size the natural order is used. |
| `VELA_NATURAL_DIC_BLOCKS` | `threads`, `nN`, `N` (one range) | CPU: run the natural-order factorisation over one range per thread, `N` ranges, or ranges of `N` cells. |
| `VELA_BLOCK_DIC` | count (`0`) | DIC over blocks of this many cells; `0` off. |
| `VELA_DIC_SEQUENTIAL_FALLBACK` | switch (`1`) | `0` doesn't repeat a stalled DIC/DILU solve with OpenFOAM's sequential factorisation. |
| `VELA_GS_PERMUTE_CELLS` | count (`65536`) | Gauss-Seidel on colour-ordered copies from this size; `0` off. |
| `VELA_PCG_FUSE_CELLS` | count (GPU: the shared-memory limit, CPU: `0`) | PCG on systems up to this size runs as one kernel; `0` off. |
| `VELA_PCG_FUSE_SHARED` | switch (`1`) | `0` keeps fewer vectors in shared memory in the fused PCG. |
| `VELA_PBICGSTAB_DEVICE` | switch (`1`) | `0` takes PBiCGStab's reductions back to the host each iteration. |
| `VELA_GATHER_SOLVE_CELLS` | count (GPU `100000`, CPU off) | Decomposed runs: systems below this size over all processes are solved on one process; `0` never. |

## GPU, memory and threads (experimental)

| Variable | Values (default) | What it does |
|---|---|---|
| `VELA_AUTO_GRAPH` | `0`, `1` (by size) | `0` never records launch graphs, `1` always. |
| `VELA_AUTO_GRAPH_CELLS` | count (`300000`) | Launch graphs are recorded below this size. |
| `VELA_HALO_OVERLAP` | switch (`1`) | `0` queues device halo exchanges on the current stream. |
| `VELA_HALO_ZERO_COPY` | switch (`1`) | `0` stages halo exchanges with copies. |
| `VELA_HOST_SCOPE_LAZY` | switch (`0`) | Linux: host copies of large arrays fetched on first touch. |
| `VELA_HOST_GEOMETRY` | switch (`0`) | Moving meshes: keep the mesh geometry on the host. |
| `VELA_MALLOC_TUNE` | switch (`1`) | `0` keeps glibc's default heap settings. Setting `MALLOC_MMAP_THRESHOLD_` or `MALLOC_TRIM_THRESHOLD_` does the same. |
| `VELA_OMP_WAIT` | `spin` (check on) | `spin` turns off the restart with brief OpenMP spinning when the cores are already busy ([parallel.md](parallel.md)). |
| `VELA_OVERSET_BATCH` | `0`, `1`, `backend` (`1`) | Overset cellVolumeWeight: compute all overlaps in one pass, on host threads (`1`, the default) or as backend kernels (`backend`); `0` turns the batched pass off. |
| `VELA_CHEM_HOST` | `0`, `1` (`1` on GPU) | GPU chemistry: also solve the costliest cells on the CPU cores. |
| `VELA_CHEM_HOST_RATIO` | number (`300`) | How much more one CPU core's cell may cost than the GPU kernel's cells. |
| `VELA_CHEM_HOST_THREADS` | number (`4`) | CPU threads assumed for that split. |
| `VELA_CHEM_WARP` | `0`, `1`, `2` (by mechanism size) | GPU chemistry: one warp per cell (`1`), also spreading the back substitutions (`2`). |
| `VELA_CHEM_WARP_MIN_SPECIES` | number (`10`) | Mechanisms with at least this many species get a warp per cell. |
| `VELA_CODED_CXX` | a compiler (`CXX`, else `c++`) | The compiler for coded entries ([coded.md](coded.md)). |
| `VELA_PHC_TIMING` | switch (`0`) | `vela polyHexcoreMesh`: print each cut-cell stage's time. |

## Validation and debug

Other `VELA_*` names in the source either repeat OpenFOAM defects for the
validation gates or print and dump internals for debugging
([stability.md](stability.md) lists them). They are not part of the
interface: leave them unset.
