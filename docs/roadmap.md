# Roadmap

## Milestone 1: incompressible flow (current)

1. **Foundations** (done): build system, CPU and CUDA backends, memory and
   execution layer, polyhedral mesh with OpenFOAM-matching geometry,
   device-resident `FvMesh`, CI, license.
2. **OpenFOAM case I/O**: dictionary parser (`#include`, macros, `$var`),
   `constant/polyMesh` (ASCII and binary), `0/` fields, writing time folders
   (done, see [io.md](io.md)).
3. **GPU numerics**: `fvc`/`fvm` grad, div, laplacian, interpolation schemes
   (linear, upwind, linearUpwind, limitedLinear, Gauss linear corrected),
   boundary conditions (fixedValue, zeroGradient, noSlip, inletOutlet,
   symmetry, empty, ...), LDU matrix assembly.
4. **GPU linear solvers**: PCG, PBiCGStab, smoothers, algebraic multigrid
   (GAMG-equivalent) for pressure; optional NVIDIA AmgX backend.
5. **Solvers**: SIMPLE (`simpleFoam`-equivalent) and PISO/PIMPLE
   (`pimpleFoam`-equivalent), laminar and k-epsilon with standard wall
   functions (done, see [solvers.md](solvers.md)); k-omega SST (next).
6. **Validation and benchmarks**: lid-driven cavity, pitzDaily,
   backward-facing step; accuracy and wall-clock against OpenFOAM.
7. **Release 0.1**.

## Later milestones

- Heat transfer and buoyancy (`buoyantSimpleFoam`, `buoyantPimpleFoam`).
- Compressible flow (`rhoSimpleFoam`, `rhoPimpleFoam`).
- Multiphase VOF (`interFoam`).
- LES models.
- Multi-GPU (domain decomposition, `decomposePar`-compatible).
- Function objects (forces, probes, field averaging).
