# Full benchmark: VelaCFD vs brae vs SPUMA vs OpenFOAM

The comparison harness (`.github/workflows/gpu-compare.yml`, `ci/gpu/compare/`)
runs every code on the same prepared cases, on one rented GPU pod. With
`codes: vela brae spuma openfoam` it runs:

| Code | What runs | Hardware |
|---|---|---|
| vela | this repository's build | the pod's GPU |
| brae | simd-ai/brae at `BRAE_COMMIT` (AGPL, built and run only) | the pod's GPU |
| spuma | CINECA SPUMA (GPL, built and run only, unmodified), the case's own application with `-pool fixedSizeMemoryPool` | the pod's GPU |
| openfoam | OpenFOAM v2412 from the openfoam.com packages, decomposed with scotch over every pod core | the pod's CPU |

No code from brae, SPUMA or OpenFOAM enters VelaCFD; they are only built
and run.

## Running it

1. Build SPUMA once. `build-spuma` compiles it with the NVIDIA HPC SDK in
   `nvcr.io/nvidia/nvhpc:25.7-devel-cuda12.9-ubuntu24.04` on a free GitHub
   runner (`build-spuma.sh`). A full OpenFOAM-sized build takes longer than
   one job, so the job saves its partial build in the Actions cache and
   stops before renting a GPU: dispatch the workflow again until it passes
   (about 2 dispatches). The finished bundle is cached, so later runs skip
   the build. `vars.SPUMA_REF` pins a SPUMA commit.
2. Dispatch `gpu-compare.yml` with `codes: vela brae spuma openfoam`, the
   provider (`runpod`) and the GPU (A100 80 GB). The summary
   (`summary.tsv`) has the median seconds per iteration of iterations
   11-60, wall time, start-up time, peak GPU memory and the last initial
   residuals of every run.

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
  - Total about 1.2-1.7 pod-hours: **about $2-3.5**.
- If the SPUMA build had to run on the pod instead (no free runner), add
  about 1-1.5 hours, about $2-3 more.

The run stops on the pod's own timeout (170 min, about $5 at most) and the
pod is always terminated by the workflow.
