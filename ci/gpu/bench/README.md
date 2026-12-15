# Full benchmark: VelaCFD vs brae vs SPUMA vs OpenFOAM

The comparison harness (`.github/workflows/gpu-compare.yml`, `ci/gpu/compare/`)
runs every code on the same prepared cases, on one rented GPU pod. With
`codes: vela brae spuma openfoam` it runs:

| Code | What runs | Hardware |
|---|---|---|
| vela | this repository's build | the pod's GPU |
| brae | simd-ai/brae at `BRAE_COMMIT` (AGPL, built and run only) | the pod's GPU |
| spuma | CINECA SPUMA (GPL, built and run only, unmodified), the case's own application with `-pool fixedSizeMemoryPool`, smoothers and preconditioners swapped for SPUMA's GPU versions (see below) | the pod's GPU |
| openfoam | OpenFOAM v2412 from the openfoam.com packages, decomposed with scotch, one rank per `OF_CELLS_PER_RANK` cells (default 20000), at most one per physical core and within the container's CPU quota; serial below that | the pod's CPU |
| openfoam1 | the same OpenFOAM, serial on one core, stopped after `OF1_TIMEOUT` seconds (default 180; enough for the median time per iteration) | one CPU core |

No code from brae, SPUMA or OpenFOAM enters VelaCFD; they are only built
and run.

## Running it

1. Build SPUMA once. `build-spuma` compiles it with the NVIDIA HPC SDK in
   `nvcr.io/nvidia/nvhpc:25.7-devel-cuda12.9-ubuntu24.04` on a free GitHub
   runner (`build-spuma.sh`). A full OpenFOAM-sized build takes longer than
   one job, so the job saves its partial build in the Actions cache and
   stops before renting a GPU: dispatch the workflow again until it passes
   (about 2 dispatches). The finished bundle is cached, so later runs skip
   the build. `vars.SPUMA_REF` pins a SPUMA commit. nvc++ would compile
   for the runner's own CPU, which the GPU pod's CPU may lack (SIGILL,
   exit 132), so the build targets Haswell (`-tp=haswell`).
2. Dispatch `gpu-compare.yml` with `codes: vela brae spuma openfoam openfoam1`, the
   provider (`runpod`) and the GPU (A100 80 GB). The summary
   (`summary.tsv`) has the median seconds per iteration of iterations
   11-60, wall time, start-up time, peak GPU memory and the last initial
   residuals of every run; `agreement.tsv` checks the residuals agree.

## Making the comparison fair

- Every code runs the same case directory: the same mesh (OpenFOAM's
  blockMesh, binary), schemes, linear solvers and tolerances, for the same
  fixed number of SIMPLE iterations (100) or time steps (40). Codes do not
  get their own tuned settings.
- The timing is the median wall time per iteration or step over iterations
  11-60, so start-up and the first iterations' set-up are not counted; the
  wall time of the whole run is reported too.
- `agreement.tsv` compares each code's last initial residuals of p and Ux
  (p_rgh and alpha.water for interFoam cases) with a reference: decomposed
  OpenFOAM if it finished cleanly, else serial OpenFOAM if it did, else none.
  Runs with a ratio outside 0.5-2, that failed, diverged (non-finite
  residuals) or printed no residuals are flagged: their timing does not
  compare like with like.
- Too many ranks make OpenFOAM slower, not faster (run 9 put 128 ranks on a
  12k-cell mesh: 2.6 s per iteration against 0.013 s serial), hence the
  cells-per-rank rule; the log states the rank count per case.
- Vela runs the cases as written (OpenFOAM-identical GAMG agglomeration and
  solvers). brae swaps the pressure solver for its own AMG-PCG; Vela's
  closest opt-ins can be shown as extra rows with `EXTRA_RUNS`, e.g.
  `pitzDailyLaminar_r20 weights VELA_GAMG_FACE_WEIGHTS=magnitude` (plain
  face-area agglomeration: 3.7x fewer V-cycles at 4.9M cells) and
  `pitzDailyPimple_r3 krylov VELA_KRYLOV_ACCELERATION=1` (PCG with a GAMG
  preconditioner: 62 -> 44 ms/step on an A100). Label them as opt-ins.
- The transient pitzDaily cases hold deltaT fixed at a tenth of the
  tutorial's, divided by the refinement factor (max Courant number about 2).
  The tutorial's 1e-4 relies on adjustTimeStep; held fixed it diverges in
  every code at r9.
- SPUMA runs the classic smoothers and preconditioners on the CPU through
  unified memory (run 10: 25-100x slower than serial OpenFOAM). Its runs
  therefore swap in its GPU versions of the same methods, as its own
  tutorials do: GaussSeidel and DICGaussSeidel -> twoStageGaussSeidel,
  symGaussSeidel -> twoStageSymGaussSeidel, DIC/DILU -> aDIC/aDILU (the log
  lists the settings). `SPUMA_STOCK=1` runs the cases unchanged. The
  "memory pool : not available" line in its logs is OpenFOAM's own host
  memory pool (an Umpire option); SPUMA's fixedSizeMemoryPool is created
  ("Create fixedSizeMemoryPool", "Memory pool occupancy" every iteration).
- Known differences to state with the results: OpenFOAM v2412 and SPUMA
  (based on it) read the v1912 tutorial cases, and decomposed OpenFOAM
  follows a slightly different iteration path than a serial run. SPUMA
  runs parts it has not ported (for example some linear solvers) on the
  CPU without saying so. SPUMA ships no interFoam (as of 1ff2d45), so
  damBreak shows "not available" for spuma; the build needs only
  simpleFoam and pimpleFoam.

## Cost estimate (2026-12)

- SPUMA build: free (public repository, standard runners), about 6-10
  runner-hours over 2 dispatches.
- GPU pod, RunPod A100 80 GB PCIe at about $1.6-1.9/hr:
  - VelaCFD and brae on the default case set: about 25 min (earlier
    vela-vs-brae runs).
  - SPUMA on the same cases: about 20-30 min (its per-iteration speed is
    in brae's range; start-up is OpenFOAM's).
  - OpenFOAM v2412 on the pod's CPU cores: about 20-40 min, mostly the
    4.9M-cell cases; plus about 3 min to install it.
  - OpenFOAM on one core: at most 3 min per case.
  - Total about 1.3-2 pod-hours: **about $2-3.5**.
- If the SPUMA build had to run on the pod instead (no free runner), add
  about 1-1.5 hours, about $2-3 more.

The run stops on the pod's own timeout (170 min, about $5 at most) and the
pod is always terminated by the workflow.
