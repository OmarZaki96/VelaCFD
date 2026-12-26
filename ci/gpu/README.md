# GPU testing on packet.ai

VelaCFD's GPU tests run on rented packet.ai machines that exist only for the
length of one test run. Everything here is set up to keep that bill small.

## How a run works

1. **Build on a free GitHub runner.** `nvcc` compiles without a GPU, so the
   code is built for both the RTX 4090 (`sm_89`) and the A100 (`sm_80`) on
   GitHub's machines. If the build fails, or there are no tests yet, no GPU is rented.
2. **Rent one GPU only to run tests.** `packet.py` picks the cheapest available
   hourly product matching the wanted GPU, registers a one-off SSH key, launches a
   pod named `velacfd-ci-<run>`, copies the prebuilt tree over SSH, runs `ctest`,
   then **terminates** the pod and deletes the SSH key.
3. **Guards:**
   - the GPU job has a 45 min timeout,
   - the run fails within 3 min if the pod's GPU isn't usable (pooled "Dynamic"
     pods can wait indefinitely for a shared GPU, so Dedicated is tried first),
   - the test step stops if it prints nothing for 15 min (`stall-guard.sh`),
   - each test has a 15 min timeout,
   - termination runs even when the job fails or is cancelled, with retries,
   - `gpu-reaper.yml` terminates any `velacfd-ci-*` machine older than 90 min
     every 3 hours,
   - the packet.ai budget is the final hard stop: $50/month, $10/day, alerts at
     50/80/100%, auto-shutdown on.

   Stopped packet.ai machines still bill, so machines are always terminated,
   never stopped.

## When it runs

| Trigger | Machine |
|---|---|
| Manual: Actions > GPU tests > Run workflow | RTX 4090 (dev), A100 80GB (bench), or A100 with the solver profiler (profile, as for the `gpu-profile` label) |
| PR with the `gpu-test` label | RTX 4090 |
| PR with the `gpu-bench` label | A100 |
| PR with the `gpu-profile` label | A100: cases fixed at 100 iterations and also run with `VELA_PROFILE=1` (phase times and counts) , `=2` (per-kernel table) and `=3` (the same with GAMG V-cycles run without CUDA graphs, per level); Nsight Systems segfaults on packet.ai pods. Logs uploaded as the `gpu-profiles` artifact (7 days) |

## Solver timing cases

When the solvers exist, the build job also generates timing cases with OpenFOAM's
`blockMesh` (`prepare-cases.sh`, on the free runner). After `ctest`, the pod runs
each case and the log ends with a `Timing summary` giving the wall time and the
last `Time =` line. Each case has a 10 min timeout. Currently:

- `pitzDailyLaminar` (`velaSimple`): the pitzDaily tutorial, laminar, `nu 1e-3`,
  no function objects, run to convergence (OpenFOAM v1912: 253 iterations).
- `pitzDailyLaminar1M` (`velaSimple`): the same, refined 9x9 in-plane (~0.99M
  cells), a fixed 100 SIMPLE iterations.

The build runner also times OpenFOAM `simpleFoam` on each case (one core), and the
summary reports the GPU speedup in total and per iteration.

## Gate runs and package checks (manual dispatch)

- `gates`: OpenFOAM validation gates (names from `ci/openfoam-gates/gates.toml`,
  space-separated) run on the pod with the GPU build against their stored
  OpenFOAM references, so the pod needs no OpenFOAM. Each gate gets 840 s; the
  log ends with a `Gate summary` (PASS/FAIL/TIMEOUT and seconds), and a failing
  gate's log is printed in full. The build then includes MPI, so decomposed
  gate cases run with `mpirun` on the pod's GPU. Gates that generate their case
  with OpenFOAM tools or read OpenFOAM's tutorials fail with a message saying
  so. Set `ctest_args` to `-R ^nothing_matches$` to skip `ctest`.
- `package_mpi`: a release tag, optionally followed by cells per side (e.g.
  `v0.9.0 1000`). The pod installs that release's CUDA `.deb` (checksum
  checked), runs a lid-driven cavity serially and with `mpirun -np 2`, prints the
  peak memory of each GPU in both runs (`PKGMPI` lines) and compares the
  decomposed fields with the serial ones. Above 200 cells per side it uses GAMG
  for p and 20 steps.
- `gpu_count`: GPUs on the RunPod pod; 2 puts the two ranks of `package_mpi` on
  separate GPUs (each rank takes local rank mod GPU count).

Runs of the same branch cancel each other, so dispatch concurrent runs from
different branches.

## What the build expects

- Top-level `CMakeLists.txt` with `VELA_ENABLE_CUDA` and `VELA_BUILD_TESTS` options.
- Tests registered with CTest (`add_test`). The build tree runs at
  `/opt/vela/build` with sources at `/opt/vela/src` on both machines.
- The CUDA runtime is linked statically (`CMAKE_CUDA_RUNTIME_LIBRARY=Static`), so
  the GPU machine needs only the NVIDIA driver. If you link cuBLAS, cuSPARSE or
  other CUDA libraries, prefer their static variants (`CUDA::cublas_static`,
  `CUDA::cusparse_static`).

## Settings

- Secret `PACKET_API_KEY` (required).
- Variables `PACKET_GPU_DEV` (default `4090 Dedicated`) and `PACKET_GPU_BENCH`
  (default `A100 PCIe Dedicated`), optional: `|`-separated substrings of packet.ai
  product names, tried in order. If none has capacity, nothing is rented and the
  run ends with a warning instead of a failure. Pooled "Dynamic" pods are left out
  by default because the pooled 4090 never got its GPU in four tries.

## Talking to packet.ai by hand

`ci/gpu/packet.py` is a stdlib-only client for the packet.ai REST API
(`https://dash.packet.ai/api/v2`, docs at `https://dash.packet.ai/llms-full.txt`).
With `PACKET_API_KEY` set: `packet.py wallet`, `packet.py pick 4090`,
`packet.py find <name>`, `packet.py terminate <id>`, `packet.py reap 0` (terminates
every CI pod now).

## Comparison with brae

`.github/workflows/gpu-compare.yml` runs VelaCFD and [brae](https://github.com/simd-ai/brae)
(a single-GPU CUDA port of OpenFOAM solvers) on identical cases on one rented A100.
Trigger it with the `gpu-compare-runpod` PR label (RunPod) or `gpu-compare` (packet.ai),
or a manual dispatch with `provider`. brae needs NVIDIA's own driver library: packet.ai
pods forward CUDA through their own small libcuda, which lacks per-thread default
streams and graph conditional nodes, so brae only runs on RunPod. RunPod
(`runpod.py`, secret `RUNPOD_API_KEY`, optional variable `RUNPOD_GPU_BENCH`) rents one
Secure Cloud GPU (A100 80GB PCIe first, then A100 SXM, H100) in a plain CUDA image
that starts sshd with a per-run key, and terminates it in an always() step; the
reaper also clears RunPod CI pods older than 3 hours. brae is AGPL-3.0: the
workflow only clones, builds and runs it at a pinned commit; none of its code enters
this repository.

- Cases (`compare/prepare.sh`, built on the free runner with OpenFOAM's blockMesh,
  binary mesh): pitzDaily laminar and kEpsilon at refinement 1, 3, 9 and 20 (12k, 110k,
  1M and 4.9M cells), 100 SIMPLE iterations; pimpleFoam pitzDaily at 3 and 9, 40 steps.
  No writes, no function objects, no residualControl.
- `compare/run.sh` (on the pod) times each run from timestamped log lines: median
  seconds per iteration over iterations 11 to 60, wall time, start-up (until the first
  iteration), peak GPU memory (nvidia-smi), and final residuals. brae runs with
  `BRAE_AMG_CACHE=0` (cold start-up), plus `BRAE_AMG_FP32=0` and
  `BRAE_PRESSURE_CASE_SOLVER=1` variants at 1M cells.
- The summary table and raw logs are printed in the job log and uploaded as the
  `compare-results` artifact (14 days).

