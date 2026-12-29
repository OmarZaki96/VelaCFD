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

> **Status: 0.11 released, early development.** `vela` runs all 103 of OpenFOAM v1912's solver
> applications and 157 of its 158 utilities, each checked against OpenFOAM on its tutorials (see
> the [supported-features matrix](docs/features.md) and the
> [tutorial compatibility list](docs/tutorial-compatibility.md)). Cases written for OpenFOAM v2412 and the
> Foundation's v11 to v14 are read too, and follow that version's formulas
> ([newer versions](docs/openfoam-versions.md)).
> Settings VelaCFD does not apply exactly are reported, never skipped
> silently. On a 1M-cell case an A100 runs about 18x faster than one
> OpenFOAM core ([details](docs/solvers.md#performance)). See the
> [roadmap](docs/roadmap.md) for what comes next.

## What it runs

| Area | OpenFOAM applications and features | Docs |
|---|---|---|
| Incompressible | simpleFoam, pimpleFoam, pisoFoam, icoFoam, nonNewtonianIcoFoam, porousSimpleFoam, SRF solvers, boundaryFoam, scalarTransportFoam, potentialFoam, laplacianFoam, shallowWaterFoam, dnsFoam | [solvers](docs/solvers.md) |
| Turbulence | RAS (k-epsilon family, k-omega family incl. SST/SAS/LM, Spalart-Allmaras, v2f, LRR, SSG), LES and DES/DDES/IDDES, wall functions | [solvers](docs/solvers.md#turbulence-models) |
| Compressible | rhoSimpleFoam, rhoPimpleFoam, rhoPorousSimpleFoam, rhoCentralFoam, sonicFoam, sonicLiquidFoam, rhoPimpleAdiabaticFoam, acousticFoam (v2412) | [compressible](docs/compressible.md) |
| Heat transfer | buoyant Boussinesq and compressible solvers, chtMultiRegionFoam / chtMultiRegionSimpleFoam / chtMultiRegionTwoPhaseEulerFoam, thermoFoam, P1 / fvDOM / view-factor / solar / laserDTRM radiation, thermal baffles | [heat transfer](docs/heat-transfer.md), [multi-region](docs/multi-region.md) |
| Multiphase | interFoam, interIsoFoam, compressibleInterFoam, interPhaseChangeFoam, multiphaseInterFoam, cavitatingFoam, driftFluxFoam, potentialFreeSurfaceFoam and the rest of the VOF family; twoPhaseEulerFoam, multiphaseEulerFoam and the reacting Euler solvers | [multiphase](docs/multiphase.md) |
| Combustion | reactingFoam, rhoReactingFoam, rhoReactingBuoyantFoam, fireFoam, chemFoam, XiFoam, PDRFoam, engine solvers (coldEngineFoam, XiEngineFoam, engineFoam) | [combustion](docs/combustion.md), [engine](docs/engine.md) |
| Particles | DPMFoam, MPPICFoam, reactingParcelFoam, sprayFoam, coal solvers and the other Lagrangian solvers, with collisions, injection, breakup and surface films; dsmcFoam and mdFoam | [Lagrangian](docs/lagrangian.md), [DSMC](docs/dsmc.md), [MD](docs/md.md) |
| Films and surfaces | surface-film regions, finite-area solvers (surfactantFoam, liquidFilmFoam) | [finite area](docs/finite-area.md) |
| Optimisation | adjointShapeOptimizationFoam, adjointOptimisationFoam (sensitivity maps and shape optimisation) | [solvers](docs/solvers.md) |
| Other physics | solid displacement, electrostatic, MHD and magnetic solvers, financialFoam | [solvers](docs/solvers.md), [electromagnetics](docs/electromagnetics.md) |
| Meshes | cyclic, cyclicAMI and periodic patches, moving meshes (solid body, mesh motion, 6-DoF), adaptive refinement, overset meshes | [solvers](docs/solvers.md#moving-meshes) |
| Meshing and utilities | blockMesh, snappyHexMesh, foamyHexMesh, mesh importers and exporters, setFields, decomposePar / reconstructPar and all but one of the v1912 utilities as `vela <utility>`; VelaCFD's own poly-hexcore, tetrahedral and surface-wrapping meshers | [utilities](docs/utilities.md), [meshing](docs/meshing.md), [poly-hexcore guide](docs/poly-hexcore-guide.md) |
| Sources | fvOptions, MRF, coded boundary conditions and sources, `#codeStream` | [fvOptions](docs/fv-options.md), [coded](docs/coded.md) |
| Post-processing | dozens of function objects (forces, probes, sets, surfaces, fieldAverage, streamLine, vtkWrite, ...) and `-postProcess` | [function objects](docs/function-objects.md) |
| Scale | decomposed multi-GPU runs with `mpirun -np N vela -parallel` | [parallel](docs/parallel.md) |
| Sweeps | many small cases at once on one GPU with `vela ensemble`, each bit-identical to its single run | [ensemble](docs/ensemble.md) |

`vela -help` lists every supported application, model, boundary condition
and scheme for the build you have.
Coming from OpenFOAM? See [Migrating from OpenFOAM](docs/migrating-from-openfoam.md)
and the [supported-features matrix](docs/features.md).

## Running

```bash
vela -case path/to/case   # runs the solver named by `application` in controlDict
vela -help                # supported applications, models, boundary conditions, schemes
```

`vela` picks the solver from `application` in `system/controlDict`
(a source build also has `velaSimple`, `velaPimple` and the other `vela*`
executables as direct entry points; the packages install only `vela`). Anything in the case that
VelaCFD does not apply exactly as OpenFOAM would is reported at start-up as
*ignored*, *approximated* or *unread* (often a misspelt keyword), and
anything that would change the answer stops the run with a named
`unsupported [...]` error; `-strict` turns the notices into errors too. The
packages install `vela` in `/usr/bin`; a source build leaves it in the build
directory. See [docs/solvers.md](docs/solvers.md)
for supported settings and validation results, and
[docs/function-objects.md](docs/function-objects.md) for the run-time
post-processing (forces, force coefficients, y+, wall shear stress, ...).
`vela setFields` sets initial fields from `system/setFieldsDict` without
OpenFOAM installed ([docs/utilities.md](docs/utilities.md)).

## Installing

Ubuntu packages (CPU or NVIDIA GPU), container images and a Windows
build: see [docs/install.md](docs/install.md).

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
