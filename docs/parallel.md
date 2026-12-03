# Decomposed (multi-GPU) runs

Status: groundwork. The pieces below are in place; a decomposed case is
still refused (`unsupported [parallel]`) until processor patches are coupled
into the equations, which builds on the coupled-patch (ghost cell) machinery
of the cyclic patches.

## Usage (when complete)

```
decomposePar
mpirun -np <n> vela -parallel
reconstructPar
```

One process per `processor*` directory and per GPU: rank r uses GPU
`localRank % nGPUs`, where localRank is the rank among the processes on the
same node. The case's `system/` and `constant/` dictionaries are read from
the case root; the mesh and the time directories from `processor<r>/`, and
results are written to `processor<r>/<time>/`, as OpenFOAM does, so
`reconstructPar` and ParaView's decomposed-case reader work unchanged.
Only rank 0 writes the log and the `postProcessing/` tables; function-object
values are reduced over all processors first.

## Building

MPI is optional. With `VELA_ENABLE_MPI=ON` (the default) and an MPI library
found by CMake (`apt install libopenmpi-dev`), `-parallel` is available;
without MPI it stops with `unsupported [parallel]`. If CMake stops with
"Imported target MPI::MPI_C includes non-existent path", the MPI runtime is
installed without its headers (OpenFOAM's packages do this): install
`libopenmpi-dev`, or configure with `-DVELA_ENABLE_MPI=OFF`. Only
`src/parallel/comm.cpp` includes `mpi.h`, so MPI's compiler flags never reach
nvcc. With a CUDA-aware MPI (detected through `MPIX_Query_cuda_support`, or
forced with `VELA_CUDA_AWARE_MPI=1`/`0`), halo buffers go from GPU to GPU
directly; otherwise they are staged through host memory.

## Design

- `vela/parallel/comm.hpp`: rank, size, reductions, point-to-point
  exchanges. Every floating-point reduction gathers all ranks' partial
  values and adds them in rank order on every rank, so results are
  identical on all ranks and from run to run, whatever MPI's reduction tree.
  Integer reductions use `MPI_Allreduce` (exact).
- **Rule:** any sum, minimum or maximum over cells or faces that decides
  something (a log line, a branch, a boundary condition's flow rate) must be
  reduced with `vela::parallel::sum/min/max`, and every rank must call the
  reduction, including ranks with no faces on the patch in question. A rank
  that returns early before a reduction hangs the run.
- `vela/parallel/processor_patches.hpp`: processor patches (`myProcNo`,
  `neighbProcNo`), the neighbouring cell centres across them (own face
  centre plus the neighbour's cell-centre-minus-face-centre vector), and
  `ProcessorHalo`, which fills one ghost slot per processor face (after the
  processor's own cells, in patch face order) with the neighbouring
  processor's cell values.
- Linear solvers: `vela/core/distributed.hpp` holds a hook the MPI layer
  sets when more than one process runs. `parallel_sum_global` and
  `parallel_sum_to_global` (`exec.hpp`) add the hook's reduction to the
  ordinary sums; PCG, PBiCGStab, smoothSolver and the residual
  normalisation use them. While the hook is set, `DeviceLoop` and
  `CapturedGraph` run their bodies directly instead of as CUDA graphs (a
  reduction over processes needs the host). Preconditioners and smoothers
  stay per processor, as in OpenFOAM.
- GAMG: residual norms and each level's correction scaling are summed over
  all processes, and every process builds the same number of levels (a
  process that has reached its coarsest size, or stagnates, repeats its
  level unchanged while others still coarsen). Small levels are not fused
  into one kernel in decomposed runs. The coarsest level is solved per
  process with its dense inverse (block Jacobi across processes), so GAMG
  needs somewhat more cycles than on one GPU.
- The pressure reference cell (`pRefCell`) refers to processor 0's mesh, as
  in OpenFOAM; with `pRefPoint` the processor with the nearest cell centre
  holds it.
- `processorCyclic` patches (a cyclic split between processors) are not
  supported; keep cyclic faces on one processor with
  `preservePatches (<cyclic patches>);` in `decomposeParDict`.
