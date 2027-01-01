# Decomposed (multi-GPU) runs

Status: decomposed cases run on the CPU backend and on GPUs, validated
against OpenFOAM v1912 run with `-parallel` (see Validation below).

## Usage

```
vela decomposePar          # or OpenFOAM's decomposePar
mpirun -np <n> vela -parallel
vela reconstructPar        # or OpenFOAM's reconstructPar
```

`vela decomposePar` and `vela reconstructPar` write the same files as
OpenFOAM's (see [utilities.md](utilities.md)), so no OpenFOAM installation
is needed.

One process per `processor*` directory and per GPU: rank r uses GPU
`localRank % nGPUs`, where localRank is the rank among the processes on the
same node. The case's `system/` and `constant/` dictionaries are read from
the case root; the mesh and the time directories from `processor<r>/`, and
results are written to `processor<r>/<time>/`, as OpenFOAM does, so
`reconstructPar` and ParaView's decomposed-case reader work unchanged.
Only rank 0 writes the log and the `postProcessing/` tables; function-object
values are reduced over all processors first.

## File handlers (`-fileHandler`, `-ioRanks`, `-roots`)

OpenFOAM's three file handlers work as in v1912, on the command line or
through `FOAM_FILEHANDLER` and `FOAM_IORANKS`:

- `uncollated` (default): one `processor<r>/` directory per rank;
- `masterUncollated`: the same files (VelaCFD's ranks write their own);
- `collated`: one `processors<n>/` directory whose files hold every
  processor's data as blocks (`decomposedBlockData`), or, with
  `-ioRanks '(0 2 ...)'`, one `processors<n>_<a>-<b>/` per group of ranks,
  each written by the group's first rank. `<time>/uniform/` objects are
  written once, as plain files. Clouds have a block on every processor
  (an empty list where a processor has no parcels).

`-roots '("dirA" "dirB" ...)'` gives ranks 1, 2, ... their own copy of the
case (the case directory's name under each root), as when the processor
directories sit on different machines; rank 0 uses the case it is started
in, and the case's `system/` comes from there. Collated and uncollated
directories are read whichever handler a run writes with, as OpenFOAM
does. `vela decomposePar -fileHandler collated` writes `processors<n>/`
(`-copyUniform` copies `uniform/` to the processors), `vela reconstructPar`
reads either form, and `mpirun -np <n> vela foamFormatConvert -parallel
-fileHandler uncollated` turns collated data into `processor<r>/`
directories (as v1912, it rewrites the clouds' `origId` to -1 and
`origProcId` to the rank).

The gate `fileHandler` (`tests/io/file_handler_validation.sh`) runs the
v1912 `IO/fileHandler` tutorial's Allrun step by step with both codes (a
4-processor `icoUncoupledKinematicParcelFoam` case with colliding parcels;
every handler, `-ioRanks`, `-roots`, decomposePar, reconstructPar and
foamFormatConvert) and compares every field, DimensionedField and cloud
file of each step, the collated files processor by processor (1e-10).

## Multi-world runs (`-world`, OpenFOAM v2412)

Several cases can run together as the worlds of one MPI job, coupled
through patches with OpenFOAM v2412's `mappedMixedField` condition and its
`sampleWorld` entry (the laplacianFoam multiWorld1/multiWorld2 tutorials):

```
# app.schema, one line per world
-np 1 vela -case left -world left
-np 1 vela -case right -world right

mpirun -app app.schema
```

Each process names its world; MPI is split by world name, so every world
runs its own case as a serial run (decomposed worlds, `-world` with
`-parallel`, are refused by `mappedMixedField`). Each process uses one host
thread share, as in decomposed runs. On its first update a coupled patch
swaps its faces with the patch `samplePatch` of world `sampleWorld` and
computes face-area-weighted AMI weights of the neighbour's faces onto its
own (the faces need not match); every update after that the two sides swap
their patch-internal values and delta coefficients and set
`refValue` = the neighbour's interpolated value, `refGradient` = 0 and
`valueFraction` = nbrDelta / (nbrDelta + myDelta), as v2412. Supported:
`sampleMode nearestPatchFaceAMI`, zero `offset`, `sampleRegion region0`,
scalar and vector fields, and `sampleDatabase true` (multiWorld1's second
run): then each update keeps this side's values to send and uses the
neighbour's values of the last exchange, which the `syncObjects` function
object makes after each time step (the worlds see each other one step
late); before the first exchange a patch uses its own patch-internal values
with valueFraction 0.5, as v2412. Refused: `weightField`, sampling the own
world. `value`, `refValue`, `refGradient` and
`valueFraction` are required, as in v2412. An error in one world stops all
of them.

`tests/parallel/multi_world_validation.sh` (gate `multiWorld`) runs two
generated cases, two worlds with non-matching faces (3 against 2 per side)
and three worlds each coupled to both others, against results stored from
OpenFOAM v2412 (agreement ~1e-15, must-fail controls on a diffusivity and on
a boundary value seen only through the couplings). The multiWorld1 and
multiWorld2 tutorials themselves, also their second runs through the database
(Allrun.addDatabase), match v2412 to 1e-15 with tight solver
tolerances.

### Temperature coupled between worlds (waterCooler)

`compressible::turbulentTemperatureRadCoupledMixed` and
`compressible::turbulentTemperatureCoupledBaffleMixed` on a `mappedWall`
whose `sampleWorld` is another world couple the temperatures of two cases,
as v2412's waterCooler tutorial does (compressibleInterFoam above
solidFoam). Each update keeps this side's patch-internal T, patch T and
kappa*deltaCoeffs (with its face centres) and sets, from what the
neighbour kept at the last `syncObjects` exchange (the neighbour's face
nearest to each face centre), valueFraction = KDeltaNbr / (KDeltaNbr +
kappa (1 + KDeltaNbr/GREAT) deltaCoeffs), refValue = the neighbour's
patch-internal T and refGradient = 0; before the first exchange a patch
uses its own values, as v2412. The exchange carries each coupling under its
own key, so a field one side does not store (v2412 gives compressibleInterFoam's
T.water and T.air the same condition) simply receives nothing. kappa is the
solver's: kappaMethod solidThermo in solidFoam, fluidThermo in
compressibleInterFoam (the phase-fraction-weighted conductivities, laminar
only). Supported: `sampleMode nearestPatchFace`, `sampleDatabase true`, zero
offsets; refused: `qr`/`qrNbr`, contact layers, `useImplicit`, `verbose`,
`thermalInertia` (fatal in v2412 too), turbulent compressibleInterFoam and
`sampleDatabase false`. `tests/heatTransfer/v2412_water_cooler_validation.sh`
(gate `v2412WaterCooler`) runs the tutorial for four steps against stored
v2412 results (temperatures ~1e-11, flow ~1e-12); the full tutorial matches
v2412 to 2e-12 with tight solver tolerances.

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

On GPUs, decomposed runs use NCCL when it is installed (`libnccl.so.2` on
the library path, NCCL 2.7 or later, e.g. `apt install libnccl2` from
NVIDIA's CUDA repository). VelaCFD loads it at run time, so building needs
neither its headers nor its library. With NCCL, every exchange between
processes runs on the GPUs without waiting for the host (see Design), which
is what makes decomposed runs scale; without it (or with `VELA_NCCL=0`)
exchanges go through MPI. The log's `Exchanges:` line says which is used.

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
- Device-resident exchanges (NCCL, `src/parallel/device_comm.cpp`):
  `parallel::initDeviceComm` starts an NCCL communicator after the GPU is
  selected and sets `dist::deviceHooks`. Halo exchanges are then a pack
  kernel and grouped `ncclSend`/`ncclRecv` straight into the ghost slots,
  queued on the current stream (messages between two processes are posted
  by neighbour, then coupling tag, since NCCL matches them in order);
  global sums of the linear solvers (`parallel_sum_to_global`) all-gather
  the partial values and add them in rank order in a kernel, bit-identical
  to the MPI path; GAMG's gathered coarse levels are gathered with grouped
  `ncclBroadcast`s. None of these waits for the host, so `CapturedGraph`
  and `DeviceLoop` record solver loops in decomposed runs too (they only
  run eagerly while `dist::hostBound()`, i.e. decomposed without NCCL).
  Without conditional graph nodes, a `DeviceLoop` replays its body as one
  graph per iteration. Exchanges in code that may be recorded must not
  allocate or touch the host: use `parallel::deviceExchange` when
  `parallel::deviceComm()` is true.
- Linear solvers: `vela/core/distributed.hpp` holds a hook the MPI layer
  sets when more than one process runs. `parallel_sum_global` and
  `parallel_sum_to_global` (`exec.hpp`) add the hook's reduction to the
  ordinary sums; PCG, PBiCGStab, smoothSolver and the residual
  normalisation use them. While the hook is set, `DeviceLoop` and
  `CapturedGraph` run their bodies directly instead of as CUDA graphs (a
  reduction over processes needs the host), unless the exchanges are
  device-resident (above). Preconditioners and smoothers
  stay per processor, as in OpenFOAM.
- Processor patches are coupled patches (`vela/mesh/coupling.hpp`), like
  cyclics: `parallel::addProcessorCouplings` gives every processor face a
  ghost cell after the cyclic ghosts, with OpenFOAM's processorFvPatch
  weights and deltas computed from the neighbour's face normal and
  cell-to-face vector. The FvMesh turns processor faces into internal faces
  to those ghosts, so every fvc/fvm operator handles them like internal
  faces. `FvContext::fillGhosts` fills the ghosts through the
  `ProcessorHalo`, and the matrices get one-sided interface entries to halo
  columns (column nCells + ghost), filled before every row product by the
  LDU addressing's halo exchange. Processor patch fields are
  `CoupledPatchField`s (type `processor`, written with their face values as
  OpenFOAM does).
- Matrix products (`Amul`, `residual`, `H`) overlap the halo exchange with
  computation: the exchange is posted, the rows without processor columns
  are computed, then the rows next to processor faces once the halo has
  arrived (same arithmetic per row, so results are unchanged). Without a
  CUDA-aware MPI, halo values are staged through pinned host buffers that
  the pack and unpack kernels access directly (one device synchronisation
  per exchange, no `cudaMemcpy`; `VELA_HALO_ZERO_COPY=0` copies instead).
- GAMG: residual norms and each level's correction scaling are summed over
  all processes, and every process builds the same number of levels (a
  process that has reached its coarsest size, or stagnates, repeats its
  level unchanged while others still coarsen). Aggregates do not cross
  processors: each processor face stays one interface entry on every coarse
  level (row: the coarse cell of its fine cell; same halo slot), and the
  coarse level's halo exchange sends the coarse cell values
  (`ProcessorHalo::coarsened`). Smoothers update the halo once per sweep,
  as OpenFOAM's interfaces do. Every halo exchange and reduction waits for
  the host (about 30 microseconds on two RTX 4090s), so the coarse levels
  are not kept distributed: once a level has at most 32768 cells over all
  processes (`VELA_GAMG_AGGLOMERATE_CELLS`, 0 disables), its matrix is
  gathered onto every process and the rest of the V-cycle runs there as a
  serial hierarchy (processor agglomeration, as OpenFOAM's
  `processorAgglomerator`), every process repeating the same work. A
  V-cycle then needs one gather of that level's right-hand side, and the
  gathered levels are fused and recorded as CUDA graphs as in a serial run.
  Its correction is scaled like the other levels' (one V-cycle is not an
  exact solve). The gathered levels keep agglomerating on face area. With
  agglomeration disabled, the coarsest levels of all processes are
  gathered into one dense matrix (up to 1024 cells in total), or else
  solved over all processes with PCG (PBiCGStab for asymmetric matrices) to
  a relative tolerance of 0.01. The distributed levels are not fused into
  one kernel and are not recorded as CUDA graphs.
- Small systems are not solved distributed: a linear system of at most
  100000 cells over all processes (`VELA_GATHER_SOLVE_CELLS`, 0 never
  gathers; GPU runs only, unless set, since CPU processes share the cores) is gathered onto every process (coefficients and right-hand
  side, one gather each per solve, on the device with NCCL) and solved
  there with the serial solver, fused and recorded as CUDA graphs, every
  process repeating the same work; each process then keeps its own cells
  of the solution. A distributed solve exchanges halo values and reduces
  over the processes several times per iteration, which on small systems
  costs more than the computation it shares out. The gathered matrix
  numbers the cells process by process, so iteration counts can differ
  slightly from a serial run's.
- The pressure reference cell (`pRefCell`) refers to processor 0's mesh, as
  in OpenFOAM; with `pRefPoint` the processor with the nearest cell centre
  holds it.
- `processorCyclic` patches (a cyclic split between processors) are
  coupled like processor patches, translational or rotational. For a
  rotation the tensor comes from the face normals of the two sides (as for
  an in-process cyclic); the neighbour's geometry, the ghost values of
  vectors and tensors and the wall points of the wall distance are rotated
  onto this side, and vector equations solve one component at a time as in
  a serial run (every process takes that path once any process has a
  rotated coupling).
- `cyclicAMI` pairs may be split between processors in any way
  (translational or rotational). The faces of both halves are gathered on
  every process at start-up and the overlap weights are computed on the
  whole pair, as in a serial run, so the results do not depend on the
  decomposition. The ghost of a face is then a weighted sum of cells that
  may live on any process: a separate halo (`AmiHalo`) sends each process
  the donor values it needs, and the matrices see the ghost as a halo
  column. GAMG coarsens it by mapping the donors through the
  agglomeration, and the gathered coarsest solve expands it into one entry
  per donor (`HaloExchange::slotDonors`). Wall distance crosses split
  pairs by gathering the neighbour half's wall points.
- `cyclicPeriodicAMI` pairs may be split too, and so may the cyclic that
  repeats them (its faces on processorCyclic patches count as its own):
  every process gathers the pair and both halves of the periodic cyclic
  and searches the periodic images on the whole pair, keeping the stored
  number of transforms as a serial run does. A pair whose periodic cyclic
  is cut counts as split even when the pair itself is on one process.
  Face fields on these patches are written as `cyclicAMI`, as v1912 does
  (it has no `cyclicPeriodicAMI` face-field type). Split `cyclicACMI`
  pairs are still refused: keep them on one processor with
  `preservePatches`.
- OpenFOAM 13 non-conformal couples (`nonConformalCyclic`, made by
  `createNonConformalCouples`) may cross processors, static or moving
  (incompressibleFluid). `vela decomposePar` writes OpenFOAM 13's faceless
  `nonConformalProcessorCyclic` patches (one per couple patch and pair of
  processors that hold its two original patches), and runs decomposed by
  OpenFOAM 13 read as they are. Every process holds the undecomposed mesh
  and stitches its couples as a serial run does, from the faces around the
  couples' original patches only (on a moving mesh again after every move,
  gathering only those faces' moved points), and keeps its part: the
  stitched faces whose two sides are its own on its `nonConformalCyclic`
  patches, the others on its `nonConformalProcessorCyclic` patch to the
  other side's process, whose ghosts an `AmiHalo` fills. On a moving mesh
  the face fields are mapped across the new stitch as in a serial run, the
  two sides of each processor couple face exchanged between their
  processes, and `vela reconstructPar` writes the moved points of each
  time. Results do not depend on the decomposition (2, 3, 4 and 6
  processors match a serial run to round-off). With the refiner as well
  (incompressibleVoF rotatingCube) the stitch follows the refined whole
  mesh: the refiner's mesh and each processor's new addressing go to the
  rebuilt solver, and the refiner's `cellZone` is the whole mesh's.
  `vela reconstructParMesh` keeps the couples' patches as they are
  (OpenFOAM 13's own reconstructPar of a mesh that snappyHexMesh made in
  parallel works too). Refused in decomposed runs: PIMPLE
  `correctMeshPhi yes` (incompressibleFluid/propeller sets it: run that
  case serially, or with `correctMeshPhi no`, where the decomposed run
  matches Vela's serial run to round-off), and couples together with split
  `cyclicAMI` pairs.
- A decomposed OpenFOAM 13/14 refiner run keeps the whole refined mesh on
  every process, since that refiner picks faces by their order in the
  whole mesh. At each write every process puts its part of that order
  beside its mesh (`velaCellAddressing`, `velaPointAddressing`,
  `velaFaceAddressing` in `processorN/<time>/polyMesh`), so that a restart
  rebuilds the same whole mesh and continues as a serial restart does.
  Without those files (an older run, or a new `decomposePar`), the restart
  rebuilds its own order and says so in a notice: it may then refine
  differently next to the processor boundaries.
- Overset in v2412 cases: v2412's own hole cutting depends on the
  decomposition (inverseDistance on the v2412 floatingBody tutorial cuts
  10852 holes on 2 processors against 8696 serially, so its decomposed run
  departs from its serial run from the first step). Vela cuts the same
  holes as a serial run on any decomposition and so matches v2412's
  serial run, not its decomposed one.
- Wall distance (meshWave, for k-omega SST, Spalart-Allmaras, LES/DES)
  crosses processor patches like OpenFOAM's FaceCellWave, iterating until
  no process has changes left.
- Surface films (kinematicSingleLayer, thermoSingleLayer) run on the film
  region's own decomposition (`decomposePar -region wallFilmRegion`, any
  split): the film mesh gets its processor halo, and a film cell's gas face
  may be on another process. Every process gathers the centres of the gas
  sample patch once and matches its film faces to them; the gas values
  next to the wall (U, p, rho, T, vapour fraction, mu) and the cloud's
  sources then travel to the film, and the film's mass and energy
  transfer, thickness and surface temperature back to the gas, through
  fixed send lists (`RemoteCells`). The contact angle force treats a
  processor face as v1912 does (its patch value is the neighbour cell's),
  and with distributed random angles each process draws its own sequence,
  as OpenFOAM does. Film summaries, Courant numbers and the cloud's film
  counters (parcels absorbed, mass absorbed, ejected, splashed) are reduced
  over the processes. A film may have several film-coupled patches (v2412
  hotBoxes: floor and boxes), and clouds may land on it, separate from it
  (curvatureSeparation, v2412 filmSeparation on finite-area films) or be
  injected from it on any process. The film's pressure terms on a processor
  face follow OpenFOAM: its correctBoundaryConditions of pPrimary and pSp
  sends the cell values before the mapped patch pushes the new ones, so the
  processor value is the one from before this step's push. The v2412
  filmFlux function object and clouds on a velocityFilmShell wall run
  decomposed too, also with processors that hold none of the film. In v2412
  cases the area film's velocity solve couples processor edges as v2412
  does (the neighbour's values subtracted, as in a serial run); v1912's
  form differs and is kept for v1912 cases. In OpenFOAM 13/14 film regions (film, isothermalFilm) the film pressure's processor values are the neighbours' cell values from before the mappedFilmPressure patch maps the fluid's pressure in (OpenFOAM sends them first), as in OpenFOAM's own decomposed runs; this makes a decomposed run differ from the serial one next to processor faces, as OpenFOAM's does (splashPanel: film velocity 3e-6 m/s at the cut from the first step). v2606's immersed moving bodies
  on a film (kinematicThinFilmIBM) run decomposed as v2606 does. Films coupled to a VOF liquid (compressibleInterFilmFoam)
  are still refused in decomposed runs.
- OpenFOAM 14 `zonalMixture` solids: OpenFOAM 14 takes a processor face's
  material from its own side (the face owner's zone), so where two zones
  meet on a processor boundary its decomposed result differs from its
  serial one. Vela follows that: the face's kappa and Cv are the own
  zone's, its energy before the first solution is the own zone's e(T), and
  after it its T is the own zone's T of the neighbour's e. Decomposed runs
  match OpenFOAM 14's own decomposed run to round-off, restarts included.
- v2606 `pureZoneMixture` solids (solidFoam): v2606's thermo also takes a
  processor face's properties from its own cell's zone. Before the first
  energy solution the face's h is the own zone's h of the neighbour's T;
  after each solution the face keeps the neighbour's h and its T is the own
  zone's T of that h. `Cp()` and `kappa()` (= `Cp() alpha`) keep the own
  zone's Cp at the face T as their neighbour value, so a face's kappa is
  the own zone's Cp times the neighbour's alpha (isotropic) and its
  harmonic-mean tensors use that Cp (anisotropic). Its decomposed run
  differs from its serial one where zones meet a processor boundary (4% of
  the temperature rise on gate `v2606MultiSolidAniso`); Vela matches the
  decomposed run (stages par and iso_par).

## Validation

`tests/parallel/parallel_validation.sh` (CI job "OpenFOAM case
compatibility") runs decomposePar cases with OpenFOAM v1912 and with
`mpirun -np N vela -parallel -strict`, reconstructs both with
`reconstructPar`, and compares at 1e-6 relative (tight solver tolerances):
cavity (pimpleFoam) on 4 (2x2) and 3 (1x3) processors, laminar pitzDaily
(simpleFoam, GAMG) on 2 and 4, and pitzDaily k-epsilon and k-omega SST
(wall distance across processors) on 4, and the cyclic cases of
`tests/solvers/cyclic_cases.sh` cut across their cyclics (processorCyclic
patches): the periodic channel (pimpleFoam) on 4, the duct with k-epsilon
on 2 and with k-omega SST on 4, the pipeCyclic tutorial with its
rotational cyclicAMI sides (refined next to one side) with the two halves
on different processors (2) and split along the pipe (3), and its k-omega
SST variant on 4, and the same pipe with its sides as a rotational cyclic
cut between processors (k-epsilon on 2 and 4, k-omega SST on 4), and
three interFoam cases: damBreak cut through the water column and the
interface on 4 (2x2) and 3 (1x3), its RAS variant (k-epsilon wall
functions) on 4, and capillaryRise with its contact-angle walls and
interface split over 4, and three moving meshes: mixerVesselAMI2D
(solidBody) with its sliding cyclicAMI on one processor (2) and split
between processors (4), movingCone translated as a whole (solidBody,
wedge, 2 and 3), and the deforming channel (displacementLaplacian, 2 and
4: the points on processor patches are interpolated from the cells of
every processor that holds them; also with the inverseDistance and
inverseVolume diffusivities on 4, inverseDistance against OpenFOAM's
serial run), and the periodic channel with its cyclic split between
processors (3), meeting the processor faces (2), and both (6), and cut on
4 where the moving wall meets the fixed one: after the point conditions,
the points shared between processors take the copy of largest magnitude
(as OpenFOAM's pointConstraints), so the corner moves, unlike in the serial
run where the later, fixed patch wins (compared with OpenFOAM's decomposed
run).
Results agree
with OpenFOAM's parallel run and with VelaCFD's serial run to about 1e-10.
Where OpenFOAM's own decomposed run differs from its serial one (split
cyclics, the AMI pipe split along its axis) the reference is OpenFOAM's
serial run. The wall-function models are the exception: VelaCFD
reproduces v1912's decomposed forms, so the k-epsilon and SST cases
(pitzDaily, the SST duct) are compared with OpenFOAM's decomposed run.
With an epsilonWallFunction, epsilon's processor values stay those of its
last solve while the wall function changes the wall cells, so the epsilon
equation's convection limiter and gradients see the old ones (VelaCFD
keeps those ghost values, VolField::freezeGhosts, until the solve). This
holds for the k-epsilon family in v1912, OpenFOAM 13 and OpenFOAM 14 cases,
not in v2412, which evaluates its coupled patches after the wall function.
So a decomposed k-epsilon or SST run with wall functions on walls that
touch the processor cut follows OpenFOAM's decomposed run, not the serial
one (the OpenFOAM 14 impeller on 2 processors: 4e-7 in epsilon after one
step; a sheared step on 2 processors: 1e-2). Set `VELA_PROCESSOR_V1912=0`
to keep the fresh values, which gives the serial run's results to
round-off on any decomposition. OpenFOAM's pitzDaily
k-epsilon on 4 processors ends 1e-3 in k from its serial run, VelaCFD's
decomposed run 2e-9 from OpenFOAM's. In v1912 F1's value on
a processor patch takes the processor face's own wall distance (meshWave's
patch distance) rather than the neighbour cell's, and omega's processor
patch values are those its last solve left: the wall function then changes
omega in the wall cells, and grad(omega) (in CDkOmega and in the omega
equation's non-orthogonal correction) and F1 on the processor faces still
see the old values. The diffusivities DkEff and DomegaEff on processor
faces are interpolated with those patch values. OpenFOAM's pitzDaily SST
on 4 processors ends 7e-3 in k from its serial run; VelaCFD's decomposed
run is 1e-7 from OpenFOAM's. `VELA_SST_PROCESSOR_V1912=0` keeps the
serial forms on processor faces (validation only): the SST AMI pipe is
compared that way with VelaCFD's serial run, since its wall distance next
to an AMI deliberately differs from OpenFOAM's (docs/solvers.md), and so
is the SST rotational pipe, which amplifies round-off so strongly that the
two serial runs end 1e-6 apart after agreeing to round-off in the first
iteration. The mixer
matches OpenFOAM's decomposed run to 1e-11, but no serial run: its walls
leave p without a fixed level, pRefCell 0 is a different cell on processor
0, and on a moving mesh the reference cell is not a mere constant
(OpenFOAM's decomposed run differs from its serial one by 1e-3 in U).
Rigid bodies moved by the flow (sixDoFRigidBodyMotion and rigidBodyMotion
on the floatingObject mesh, the body cut between 2 processors) match
OpenFOAM's decomposed run to about 1e-6 after 5 steps: the flow starting
from rest amplifies round-off, so the decomposition alone moves either
code by about 1e-5 and the serial run is not a reference.
Surface films on reactingParcelFoam's rivuletPanel (gas split 2x2, film
4x1, so many film cells sample the gas on another processor): the
tutorial's kinematic film with random contact angles matches OpenFOAM's
decomposed run to 1e-15, and an evaporating thermoSingleLayer film over
the solved gas matches OpenFOAM's decomposed run to 6e-10. OpenFOAM's
decomposed evaporating film drifts from its serial run (3e-4 in the film
velocity at 0.01 s, from the second step) through the lagging processor
values of the film's pressure terms (above), and VelaCFD's follows it.
v2412's hotBoxes, with parcels landing on a two-patch film, matches
OpenFOAM v2412's decomposed run to 1e-11 (gate v2412HotBoxesFilm).
Each case has a must-fail control (nu changed by 0.1%), and a determinism
gate requires identical bytes from two decomposed runs (and different bytes
after a one-ULP change of nu).

The finite-area solvers' decomposed runs (processor area patches) are
gated in `tests/finiteArea/finite_area_validation.sh`; see
docs/finite-area.md.

The periodic channel is compared with OpenFOAM's serial run once a cyclic
is split between processors:
OpenFOAM's decomposed channel differs from its serial run by up to 3e-3 in
U from the first time step (cut in y, without processorCyclic patches, it
matches to 1e-11). The cause is in the start files: OpenFOAM's `decomposePar`
writes the cells' own values, not the neighbour's, on the processorCyclic
patches of 0/U, and its solver starts from them. A restart from its later
times matches to round-off (v1912 and v2412). Its SST duct (1e-4 in k from the serial run) is matched
as described above.

Limited convection schemes (`limitedLinear`, `vanLeer`, ...) on a uniform
or nearly uniform field are sensitive to round-off, in VelaCFD as in
OpenFOAM: where the face difference is exactly zero the limiter takes the
sign of a round-off-sized cell gradient, which depends on the order the
faces are summed in, and that order differs between a decomposed and a
serial run. From a uniform start (the pitzDaily tutorial's k and epsilon)
the two runs then differ by about 1e-2 after the first iteration (VelaCFD's
serial run matches OpenFOAM's serial run there, since the mesh geometry is
identical to the last bit). From a non-uniform start the round-off of the
decomposed sums still grows by about 3x per iteration through the limiter,
to 1e-3 to 1e-2 after 50 iterations (pitzDaily k-epsilon, 2 processes), so
the decomposed comparisons with limitedLinear run 10 iterations from a
non-uniform start. Upwind and linear schemes do not have this sensitivity;
the 2-GPU check (`ci/gpu/multi/prepare.sh`, 200 iterations) uses upwind k
and epsilon for that reason.

Each process uses its share of the node's cores for OpenMP (cores divided
by the processes on the node) unless `OMP_NUM_THREADS` is set: oversubscribed
OpenMP threads make the halo exchanges wait on each other's spinning threads.

Separate runs on one machine (two cases at once, or a script that starts
several) compete in the same way: OpenMP threads spin for a while at every
barrier before they sleep, and with more threads than cores each barrier
waits for a time slice. Two 4-thread pitzDaily runs on 4 cores took 270 s
side by side against 0.5 s alone. So on Linux each CPU run notes its thread
count in `/dev/shm/vela-omp-<uid>/` (a file per process, removed at exit),
and a run that finds the cores already taken, by other Vela runs or by
other busy programs, restarts itself once with brief spinning
(`GOMP_SPINCOUNT=1000`, `KMP_BLOCKTIME=0`). The same two runs then take
2.5 to 2.9 s. A run on an idle machine keeps the OpenMP runtime's default
waiting, since brief spinning costs a single run 3% to 26% (damBreak at
145k cells). Waiting changes no result. Any `OMP_WAIT_POLICY`,
`GOMP_SPINCOUNT`, `KMP_BLOCKTIME` or `KMP_LIBRARY` setting wins, and
`VELA_OMP_WAIT=spin` turns the check off. Setting `OMP_NUM_THREADS` so that
the runs' threads add up to the cores is still the fastest.
