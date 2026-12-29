# VelaCFD architecture

This document records the design decisions that every module builds on.
Change it in the same PR as any change to these rules.

## Goals

1. **GPU-resident.** After start-up, the mesh, fields, matrices and solver
   workspaces stay in GPU memory. Host-device copies happen only for I/O,
   logging of scalar residuals, and boundary-condition dispatch metadata.
2. **OpenFOAM-compatible.** Cases are read and written in OpenFOAM's format,
   and numerics follow OpenFOAM's definitions (geometry, interpolation
   weights, schemes, boundary conditions, solver controls), so results can be
   compared directly and users can migrate without rewriting cases.
3. **One kernel source, two backends.** Every kernel is written once and runs
   on CUDA or on the CPU reference backend. The CPU build lets tests run in CI
   without a GPU and gives a reference for debugging GPU results.
4. **Deterministic.** The same case on the same GPU gives bitwise-identical
   results run to run. Reductions use fixed-order trees; face-to-cell
   accumulation uses gather loops instead of atomics.

## Layers

```
apps/        executables vela, velaSimple, velaPimple                 (docs/solvers.md)
solvers/     SIMPLE/PIMPLE algorithms, case field set-up and output    (docs/solvers.md)
functionObjects/ controlDict functions: forces, yPlus, ... (docs/function-objects.md)
utilities/   pre-processing utilities: setFields, topoSet sources  (docs/utilities.md)
models/      momentum transport: laminar, RAS k-epsilon and k-omega SST, wall functions
fv/          fields, boundary conditions, fvMatrix, fvc/fvm, schemes (docs/numerics.md)
linalg/      LDU matrix, Krylov solvers, preconditioners, GAMG       (docs/numerics.md)
io/          OpenFOAM dictionaries, polyMesh, fields, time folders   [I/O thread]
mesh/        PolyMesh (topology) -> FvMesh (device geometry)
core/        config types, Vec3, Tensor, Array/Span memory, parallel_for
```

Lower layers never include higher ones.

## Core (`include/vela/core`)

- `config.hpp`: `vela::label` is `int32_t` (as OpenFOAM's default 32-bit
  labels), `vela::scalar` is `double` unless `VELA_SINGLE_PRECISION`.
  `VELA_HD` marks host/device functions; `VELA_LAMBDA` is a host/device
  capture-by-value lambda.
- `vector.hpp`: `Vec3`, an array-of-structs 3-vector. A warp reading
  consecutive `Vec3`s still reads one contiguous span, so loads coalesce.
- `tensor.hpp`: `Tensor` (rank 2, OpenFOAM index convention
  `grad(U)_ij = dU_j/dx_i`) and `FieldTraits<T>` / component helpers that let
  operators be written once for `scalar`, `Vec3` and `Tensor`.
- `memory.hpp`: `Array<T>` owns backend memory (device memory with CUDA),
  is move-only, and only exposes contents through explicit copies
  (`assign`, `toHost`). `Span<T>` is the non-owning view captured by kernels.
  With CUDA, freed blocks go to a size-keyed cache and are handed out again
  directly (safe because all device work is ordered on one stream); new
  blocks come from the device's stream-ordered pool (`cudaMallocAsync`). So
  temporary fields cost neither `cudaMalloc` nor a device synchronisation.
- `exec.hpp`: `parallel_for(n, f)`, `parallel_sum<T>(n, f)` and
  `parallel_max<T>(n, f, init)`. With CUDA these become a grid-stride kernel
  and a block reduction into preallocated buffers (partial results combined
  on the host in block order, so deterministic for a given n); on the CPU,
  OpenMP loops.

`parallel_sum_to(n, f, out)` writes a sum to device memory without the host
waiting (the last block combines the partial results), and `CapturedGraph`
records a fixed sequence of such launches once as a CUDA graph and replays
it, re-recording when the pointers it depends on change. GAMG V-cycles run
this way.

**Automatic graphs** (`src/core/deferred.cpp`) do the same for everything
else on small meshes. `parallel_for`, `parallel_sum_to`, `single_block` and
`parallel_blocks` queue their launch (launcher, size, a byte copy of the
lambda) instead of launching; anything that needs the device up to date
(a copy to or from the host, a host-waiting reduction, a `CapturedGraph` or
`DeviceLoop`, `mem::synchronize()`, freeing device memory) flushes the
queue first, in order. A flushed sequence whose bytes equal those of an
earlier one (same kernels, sizes, pointers and values) is recorded as a
CUDA graph the second time and replayed from then on. A sequence that has
the same kernels and sizes as a recorded one but other arguments (a
per-step scalar, a temporary at another address) replays the closest
recorded graph of that shape after pointing its differing kernel nodes at
the new arguments (`cudaGraphExecKernelNodeSetParams`; `parallel_for`
launches only); a shape keeps up to four graphs, so sequences that recur
exactly keep their own. Any other sequence is launched as it is. The same
kernels run in the same order with the same arguments either way, so
results are bit-identical; `VELA_PROFILE` counts the updated nodes. Solvers call
`mem::orderFreeBlocks()` at the start of each step, so temporaries get the
same addresses every step. On by default up to 300000 cells
(`VELA_AUTO_GRAPH_CELLS`); `VELA_AUTO_GRAPH=0` turns it off and `=1` forces
it on, also on the CPU backend, where it only queues (a test of the flush
points). `VELA_AUTO_GRAPH_DEBUG=<file>` writes each flushed sequence, to
find launches whose arguments change between steps.

**Rule for kernel lambdas:** capture small values (bool, int, enum) as
`Word<T>` and give structs captured by value no implicit padding. Padding
bytes hold stack garbage, which makes equal launches look different and
keeps their sequence from replaying as a graph.

**Performance rule:** inside iteration loops, avoid host copies of field
data and anything that synchronises the device other than the reductions a
linear solver needs; each launch or sync costs microseconds, which dominates
on small meshes (issue #10). The solvers log wall time for setup, iterations
and writing before `End`; with `VELA_PROFILE=1` they also log time per
phase (momentum and pressure assembly and solve, turbulence), synchronising
the device at each phase boundary, with the number of kernel launches, graph
launches and host-waiting reductions (`execCounters()`), and host-device
copies and allocations (`mem::transferCounters()`), per iteration. Use
`fillArray` (`vela/core/fill.hpp`) for uniform values instead of copying a
host vector. `VELA_PROFILE=2` additionally times each kernel (by its lambda's
enclosing function), allocation and copy, waiting for the device before and
after each one, and logs a table of the most expensive with the mean and
maximum time per call. GAMG work is listed per level. `VELA_PROFILE=3` also
runs `CapturedGraph` launches directly instead of replaying the graph, so the
kernels inside a V-cycle appear in the table (slower overall; use it to see
where a cycle's time goes, not for totals).

**Rule:** a source file that includes `exec.hpp` must be listed in
`VELA_CUDA_SOURCES` (or added with `vela_add_test`), so nvcc compiles it in
GPU builds. A compile-time `#error` enforces this.

**Finding host code that uses device memory** (`VELA_DEVICE_CHECK`). A host
loop over `Array::data()`, or a kernel that captured a pointer into a
`std::vector`, works on the CPU backend and crashes on a GPU. On Linux the CPU
backend can find both without a GPU:

```sh
cmake -S . -B build-check -DVELA_ENABLE_CUDA=OFF -DCMAKE_CXX_FLAGS=-g1
cmake --build build-check -j
VELA_DEVICE_CHECK=1 LD_PRELOAD=build-check/tests/libvela_heap_guard.so build-check/vela -case <case> 2> check.log
python3 tests/tools/device_check_report.py check.log
```

Array memory is then readable and writable only while a kernel or an explicit
copy runs, and (with the preloaded library) memory from `operator new` only
while no kernel runs. A run goes on after a finding, with unchanged results;
it ends with the list of places and exit status 86. With
`VELA_DEVICE_CHECK_LOG=<dir>` the lists go to files there and the exit status
stays the run's own, so a validation script can run under the check. It sees
only code that runs, not kernels that captured a pointer to a stack variable,
nor code compiled for CUDA only. A small case takes about 7 times longer.

`adjointOptimisationFoam` loops over its fields on the host throughout. It calls
`mem::setHostVisibleArrays()`: on a GPU its arrays are managed memory and the
host waits after every kernel, which is slow but correct.

## Mesh (`include/vela/mesh`)

- `PolyMesh` is the host-side topology in OpenFOAM's polyMesh layout: points,
  polygonal faces (CSR), owner, neighbour, patches. Internal faces come
  first, sorted by owner (upper-triangular, or with a cell's neighbours in
  any order as OpenFOAM allows), with normals from owner to neighbour;
  boundary faces follow, grouped by patch, with outward normals.
  `validate()` checks all of these invariants.
- `computeGeometry` uses the same face-triangle and cell-pyramid
  decomposition as OpenFOAM, with the same operations in the same order, so
  cell centres and volumes are identical to OpenFOAM's to the last bit
  (ASCII numbers are read in long double and rounded, as OpenFOAM reads
  them). Limited convection schemes on flat fields depend on that round-off.
- `FvMesh` is built once from a `PolyMesh` and uploads the solver-facing
  data: owner, neighbour, `Sf`, `magSf`, `Cf`, `C`, `V`, linear interpolation
  `weights`, `deltaCoeffs`, `nonOrthDeltaCoeffs`, and a cell-to-face CSR
  (`cellFaceOffsets`, `cellFaces`). Kernels receive the POD `FvMeshView`.
- Patches stay on the host. Boundary conditions are launched per patch over
  the contiguous face range `[start, start+size)`.

### Coupled patches (`vela/mesh/coupling.hpp`)

Coupled patches (`cyclic`, `cyclicAMI`, `cyclicACMI`, `cyclicPeriodicAMI` and, in decomposed runs, `processor`)
are ghost cells. Every face of a coupled patch gets
one ghost, numbered after the owned cells (`nCells + g`, in patch order and
patch face order), and `FvMesh` turns the face into an extra internal face
whose neighbour is its ghost:

    FvMesh faces: [polyMesh internal][coupled faces, neighbour = ghost][boundary faces]

Boundary-face indices (`f - nInternalFaces`) are those of the polyMesh, so
boundary arrays need no remapping, but `FvMesh::patches()` starts are
shifted by `nGhosts` and `hostGeometry()` face arrays are in FvMesh
numbering (code that walks polyMesh faces must not index them directly).
Coupled faces use the patch's own weights and delta (OpenFOAM
`cyclicFvPatch`), so every fv operator treats them as internal faces.

A ghost holds the neighbour value as seen from this side (OpenFOAM's
`patchNeighbourField`): `ghost = R (sum_k w_k x[donor_k])`, one donor with
weight 1 for cyclic, several for AMI, none for processor patches (filled by
the halo exchange). Volume fields store `nCells + nGhosts` values;
`VolField::updateGhosts()` refreshes the ghosts and every fvc/fvm operator
calls it first, so ghosts never lag the owned values.

`cyclicAMI` weights are computed on the host when the mesh is built (and
again when it moves), with OpenFOAM v1912's own `faceAreaWeightAMI` walk.
The owner patch (the lower index) is the source. Starting from the source
face nearest a target face, it walks the source faces through their edge
neighbours. Each source face is seeded with a target face its
predecessor visited, and walks the target faces whose normals are within
89 degrees of the face they are reached from, expanding only those that
overlap by more than 1e-6 of the face. Source faces then covered less
than half are walked again from their nearest target face. As in v1912,
their first overlaps stay on the source side, so such faces count a few
overlaps twice. The overlap is v1912's face-area intersection: the source
face's triangles (v1912's face triangulation) are cut by the planes
through the target triangles' edges along the difference of the face
normals. The weights are the overlaps normalised to sum to 1 (conformal),
and the covered fraction is taken over the triangle area sum. On snapped
interfaces with gaps and sharp edges (pimpleFoam/RAS/propeller) both
sides' weight sums agree with v1912 face by face. The patch weights and
delta then use the AMI-interpolated neighbour deltas (OpenFOAM
`cyclicAMIFvPatch`). `lowWeightCorrection` is honoured; a face with no
overlap at all stops the run. `cyclicACMI` and the periodic images of
`cyclicPeriodicAMI` keep a direct overlap search (all target faces whose
bounding boxes meet the face, the overlap measured along the bisector of
the two normals).

`cyclicACMI` is an AMI pair that is only partly covered (OpenFOAM v1912's
form). Each face's coverage, clamped to [1e-10, 1 - 1e-10], is its mask:
the ACMI face areas are multiplied by it and the faces of its
`nonOverlapPatch` (an ordinary wall patch with the same faces) by one minus
it, before the cell centres and volumes are computed; the AMI weights come
from the unscaled faces. A face with no overlap interpolates to zero: its
ghost has no donors (an interface entry with weight 0, whose diagonal share
`rowDiagShare` stays 1 so the matrix diagonal is unchanged) and its weight
is 1. Wall functions on the `nonOverlapPatch` blend the wall values of a
cell by the face weights (one minus the mask), as OpenFOAM's weighted
`manipulateMatrix`, and constrain only cells with a weight above 1e-5.
Unlike `cyclicAMI`, ACMI faces keep the pressure equation's flux
correction (OpenFOAM's `cyclicACMIFvPatch` is not a `cyclicAMIFvPatch`).
An ACMI pair split between processors is refused (`preservePatches`).

`cyclicPeriodicAMI` is a `cyclicAMI` whose neighbour patch is repeated by
the transform of its `periodicPatch` (a translational or rotational
`cyclic`, including a `cyclicSlip`), so that sides offset along the period
still cover each other. The images follow OpenFOAM v1912's search
(`cyclicPeriodicAMIPolyPatch::resetAMI`): the owner patch starts from the
stored `nTransforms` (reduced by `nSectors` when given), adds images of one
side or the other until the average covered fractions of both patches are
within `matchTolerance` of one (at most `maxIter` images), turns to the
other side whenever an image adds less than the previous one, and stores
the mean of the old and final positions for the next mesh motion. The
neighbour patch uses the owner's images inverted. Field values are not
transformed across images (v1912 does not either). A donor's image shift
(translational periods) is kept in `Couplings::donorPointShift` for the wall
distance. Overlaps below 1e-6 of the owner-side face are dropped on both
sides, as v1912 drops them once for the pair.

Rotational couplings rotate vectors: a vector equation is solved one
component at a time like OpenFOAM's segregated solve, with the implicit
coefficient of component d scaled by `R_dd` and the cross-component terms
moved to the source from the current donor values.

In the matrix, coupled faces are one-sided *interface entries*
(`linalg::InterfaceAddressing`): row `owner`, column `donor` (or the halo
slot `nCells + g` for processor ghosts), coefficient `upper[nFaces + g]` times
the donor weight. Row products, Gauss-Seidel and Jacobi include them, DIC/DILU
skip them (as OpenFOAM's preconditioners skip interfaces), and GAMG
agglomerates across them on the first level. Halo columns are read from a
buffer that a `linalg::HaloExchange`, set on the `LduAddressing`, fills
before every row product (`LduAddressing::updateHalo`).

### Face loops versus cell-gather loops

Flux computation is a loop over faces. Summing face contributions into cells
would need atomics in a face loop (non-deterministic with floating point and
contended on the GPU), so cell updates use a loop over cells that gathers its
faces through `cellFaces`, with `faceSign(c, f)` giving +1 for owned faces.
The LDU matrix's off-diagonal addressing follows the same pattern.

## Precision

Double precision by default. Consumer GPUs (RTX series) have roughly 1/64-rate
FP64, data-centre GPUs (A100, H100) roughly 1/2 rate; performance work should
be measured on both. Mixed precision is an option, not a default: `mixedPrecision yes;` in a GAMG
solver runs its V-cycle in FP32 inside the FP64 Krylov solve
([numerics.md](numerics.md)).

## Testing

- Unit tests are dependency-free executables (`tests/test_util.hpp`),
  registered with `vela_add_test()` and run by CTest.
- CI builds and runs every test on the CPU backend, and compiles the CUDA
  backend. GPU execution tests run on rented GPU machines (see the GPU
  testing setup) before merging numerics changes.
- Validation against OpenFOAM uses its tutorial cases (cavity, pitzDaily,
  backward-facing step) and compares fields and residual histories.

## Performance

Measured speed and the profiling tools are described in
[solvers.md](solvers.md#performance); planned optimisations are in the
[roadmap](roadmap.md).
