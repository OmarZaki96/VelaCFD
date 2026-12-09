# Ensemble runs (many small cases at once)

Status: available on the CPU and CUDA backends. Every case of an ensemble
writes exactly the bytes it writes when run alone (see Validation below).

## Usage

```
vela ensemble [-jobs <n>] [-log <name>] [-caseList <file>] [-strict]
              [-notices all] [-solver <application>] <case>...
```

Each case is an ordinary OpenFOAM case directory, run with the solver its
`system/controlDict` names (or `-solver`), as `vela -case <case>` would.
Cases may use different solvers. Each case writes its log to
`<case>/log.vela` (`-log` changes the name); the console shows one line per
finished case and a summary:

```
$ vela ensemble -jobs 4 cavity_nu*/ pitzDaily damBreak
vela ensemble: 6 cases, 4 at once (cuda)
  done   cavity_nu1/ (icoFoam, 0.31 s)
  ...
vela ensemble: 6 of 6 cases finished in 1.12 s (sum of case times 2.94 s)
```

- `-jobs <n>`: cases running at the same time (default: all of them, at most
  8). The others start as running cases finish.
- `-caseList <file>`: case directories, one per line (`#` starts a comment),
  added to those on the command line.
- A case that fails (an error, or an `unsupported [...]` setting) is reported
  in the summary and in its log; the other cases carry on. The exit code is
  the largest of the cases' exit codes.
- `-parallel` is refused: an ensemble runs whole cases side by side. Run a
  decomposed case on its own with `mpirun`.

Parameter sweeps are the typical use: make one copy of the case per
parameter value (with `vela foamDictionary -set` or `sed`), then run them
all with one `vela ensemble`.

## Why

A small case (a few thousand to a few hundred thousand cells) leaves most
of a GPU idle: each kernel launches only a few blocks, and the time step is
dominated by launch latency and the host. Running several such cases at
once lets their kernels overlap on the GPU, so the ensemble finishes in much
less than the sum of the cases' times. Large cases fill the GPU on their
own and gain little.

## Design

Each case runs on its own host thread, as an unchanged solver: same
kernels, same launch order, same linear-solver arithmetic. What the
solvers used to keep once per process is now kept once per thread:

- the CUDA stream: the build uses per-thread default streams
  (`CUDA_API_PER_THREAD_DEFAULT_STREAM`), so each case launches on its own
  stream and cases overlap on the GPU; device synchronisation is per stream;
- reduction buffers, CUDA-graph capture streams and graph caches (graphs
  are captured with the thread-local capture mode);
- the device and pinned-host block caches of the memory pool;
- the notices (each case's `-strict` checks and its summary), the case
  overlay, profiling counters and solver settings read once per run.

Process-wide state that is not per case (the coded-library cache, MPI
state) is guarded or unused in ensembles. Output a solver writes to
`std::cout`/`std::cerr` outside its log goes to that case's log too.

On the CPU backend each case gets an equal share of the cores
(`OMP_NUM_THREADS` overrides it). The sums of OpenMP reductions depend on
the number of threads, so a CPU ensemble case matches a single run made
with the same `OMP_NUM_THREADS`. GPU results do not depend on the number
of cases running.

`ExecutionTime` in a case's log is the process's CPU time, which in an
ensemble includes the other cases.

## Validation

- `tests/ensemble/ensemble_validation.sh <build-dir>`: four icoFoam cavities
  with different viscosities, pitzDaily (simpleFoam, kEpsilon, 20
  iterations) and damBreak (interFoam, setFields) are run alone, then as
  one ensemble (all at once, then 3 at a time). Every file each case writes
  must be identical (`diff -r`). Controls: one sweep case compared with
  another must differ; a case naming an unknown application must fail
  alone, with the ensemble exiting non-zero and the other cases' results
  unchanged.
- `test_determinism` (ctest, CPU and GPU): four cavities (laminar PIMPLE
  with GAMG, and dynamicKEqn LES) run concurrently on four threads must give
  the bits of the same runs made one after the other.
