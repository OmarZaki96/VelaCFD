# VelaCFD

**A GPU-native finite-volume CFD solver, built on CUDA, that runs OpenFOAM cases.**

VelaCFD aims to cover as much of OpenFOAM's functionality as possible while
being designed for the GPU from the ground up: the mesh, fields, matrices and
linear solvers live in GPU memory for the whole run, and every operator is a
data-parallel kernel. Existing OpenFOAM cases (`constant/polyMesh`, `0/`,
`system/`, `constant/`) are read directly and results are written as
OpenFOAM time folders, so ParaView and existing post-processing keep working.

> **Status: early development.** The core data structures are in place. The
> first milestone is incompressible flow, steady (`simpleFoam`) and
> transient (`pimpleFoam`), with k-epsilon and k-omega SST turbulence. See
> the [roadmap](docs/roadmap.md).

## Building

Requirements: CMake 3.24+, a C++17 compiler, and the CUDA Toolkit 12.x or
newer for the GPU backend.

```bash
# GPU build (default targets: A100, RTX 30xx/40xx, H100)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure

# CPU reference build, no CUDA required (used for tests and development)
cmake -S . -B build-cpu -DVELA_ENABLE_CUDA=OFF
cmake --build build-cpu -j
ctest --test-dir build-cpu --output-on-failure
```

Options:

| Option | Default | Meaning |
|---|---|---|
| `VELA_ENABLE_CUDA` | `ON` | CUDA backend; `OFF` builds the OpenMP CPU reference backend |
| `CMAKE_CUDA_ARCHITECTURES` | `80;86;89;90` | GPU architectures to compile for |
| `VELA_SINGLE_PRECISION` | `OFF` | Use `float` instead of `double` |
| `VELA_BUILD_TESTS` | `ON` | Build unit tests |

## Design

See [docs/architecture.md](docs/architecture.md). In short: one source of
truth for every kernel (written as host/device lambdas, run by CUDA or by the
CPU reference backend), face-based unstructured mesh data resident on the
GPU, cell-gather addressing so that results are deterministic without
atomics, and double precision by default.

## License

VelaCFD is free for personal and other noncommercial use under the
[PolyForm Noncommercial License 1.0.0](LICENSE.md). **Commercial use requires
written approval from the owner**; see [COMMERCIAL.md](COMMERCIAL.md).

OpenFOAM® is a registered trademark of OpenCFD Ltd. VelaCFD is not approved
or endorsed by OpenCFD Ltd or the OpenFOAM Foundation, and contains no
OpenFOAM source code. It reads and writes the OpenFOAM case file format for
compatibility.
