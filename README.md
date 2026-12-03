# VelaCFD

[![CI](https://github.com/OmarZaki96/VelaCFD/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/OmarZaki96/VelaCFD/actions/workflows/ci.yml)
[![License: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/license-PolyForm%20Noncommercial%201.0.0-blue)](LICENSE.md)
[![CUDA 12.x](https://img.shields.io/badge/CUDA-12.x-76B900?logo=nvidia&logoColor=white)](https://developer.nvidia.com/cuda-toolkit)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://en.cppreference.com/w/cpp/17)
[![Conventional Commits](https://img.shields.io/badge/Conventional%20Commits-1.0.0-fe5196?logo=conventionalcommits&logoColor=white)](https://www.conventionalcommits.org)

**A GPU-native finite-volume CFD solver, built on CUDA, that runs OpenFOAM cases.**

VelaCFD aims to cover as much of OpenFOAM's functionality as possible while
being designed for the GPU from the ground up: the mesh, fields, matrices and
linear solvers live in GPU memory for the whole run, and every operator is a
data-parallel kernel. Existing OpenFOAM cases (`constant/polyMesh`, `0/`,
`system/`, `constant/`) are read directly and results are written as
OpenFOAM time folders, so ParaView and existing post-processing keep working.

> **Status: 0.2, early development.** Incompressible flow works, steady
> and transient (`vela` runs simpleFoam, pimpleFoam, pisoFoam and icoFoam
> cases), laminar or with the k-epsilon and k-omega SST models and standard
> and blended wall functions, matching OpenFOAM's results on its tutorials.
> Settings VelaCFD does not apply exactly are reported, never skipped
> silently. On a 1M-cell case an A100 runs about 18x faster
> than one OpenFOAM core ([details](docs/solvers.md#performance)). See the
> [roadmap](docs/roadmap.md) for what comes next.

## Running

```bash
vela -case path/to/case   # runs the solver named by `application` in controlDict
vela -help                # supported applications, models, boundary conditions, schemes
```

`vela` runs simpleFoam, pimpleFoam, pisoFoam and icoFoam cases (`velaSimple`
and `velaPimple` remain as direct entry points). Anything in the case that
VelaCFD does not apply exactly as OpenFOAM would is reported at start-up as
*ignored*, *approximated* or *unread* (often a misspelt keyword), and
anything that would change the answer stops the run with a named
`unsupported [...]` error; `-strict` turns the notices into errors too. The
executables are in the build directory. See [docs/solvers.md](docs/solvers.md)
for supported settings and validation results, and
[docs/function-objects.md](docs/function-objects.md) for the run-time
post-processing (forces, force coefficients, y+, wall shear stress, ...).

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
| `VELA_BUILD_APPS` | `ON` | Build the solver executables |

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

## Contributing

Contributions are welcome. Please read [CONTRIBUTING.md](CONTRIBUTING.md)
(including the contribution licensing terms) and the
[Code of Conduct](CODE_OF_CONDUCT.md). Report security issues privately as
described in [SECURITY.md](SECURITY.md). Notable changes are listed in the
[changelog](CHANGELOG.md).
