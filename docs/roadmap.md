# Roadmap

VelaCFD follows the OpenFOAM feature set, one solver family at a time, and
keeps every solver's results comparable with OpenFOAM's. Versions follow
[Semantic Versioning](https://semver.org/); before 1.0 a minor release may
change behaviour. Planned work is tracked in GitHub milestones; this page is
the overview.

## 0.1: incompressible flow (released)

- OpenFOAM case I/O: dictionaries, `constant/polyMesh`, fields (ASCII,
  binary, gzip), time directories that OpenFOAM and ParaView read
  ([io.md](io.md)).
- GPU finite-volume operators and boundary conditions, LDU matrices, PCG,
  PBiCGStab, smoothSolver and GAMG with CUDA-graph V-cycles
  ([numerics.md](numerics.md)).
- `velaSimple` (simpleFoam) and `velaPimple` (pimpleFoam, pisoFoam),
  laminar, k-epsilon and k-omega SST with standard and blended wall
  functions ([solvers.md](solvers.md)).
- Validated against OpenFOAM v1912 on cavity, pitzDaily and
  backwardFacingStep2D. About 18x one OpenFOAM core on a 1M-cell laminar
  pitzDaily on an A100 ([solvers.md](solvers.md#performance)).

## 0.2: speed and usability

Performance (each estimate is the share of a 1M-cell SIMPLE iteration on an
A100, measured with `VELA_PROFILE=2`):

- **Fuse the coarse GAMG levels.** Levels below about 4,000 cells do almost
  no work but cost about 16 kernel launches each; solving them in one
  single-block kernel saves about 7%.
- **Skip `empty` patch faces.** 2D cases spend 5-7% evaluating boundary
  conditions and gradients on the two million `empty` faces, which
  contribute nothing.
- **Coarsest-level inverse on the GPU.** It runs on the host today (about
  1.5%).
- Fewer launches in the momentum smoothSolver (Gauss-Seidel colours, about
  11%), and CUDA graphs for the rest of the SIMPLE/PIMPLE loop. This is what
  makes small meshes (around 10k cells, currently launch-bound and about as
  fast as one CPU core) worth running on a GPU.
- Cell renumbering (reverse Cuthill-McKee) at load time for memory locality.

Usability:

- Function objects: `residuals`, `forces`/`forceCoeffs`, `probes`,
  `fieldAverage`, `yPlus`, `wallShearStress`.
- More boundary conditions (`totalPressure`, `flowRateInletVelocity`,
  `pressureInletOutletVelocity`, `turbulentIntensityKineticEnergyInlet`,
  `turbulentMixingLengthDissipationRateInlet`/`FrequencyInlet`, cyclic).
- Prebuilt binaries and a container image.

## 0.3: more turbulence models and multi-GPU

- RAS: realizable k-epsilon, RNG k-epsilon, Spalart-Allmaras, k-omega.
- LES: Smagorinsky, WALE, kEqn, with `pimpleFoam`.
- Multi-GPU domain decomposition with CUDA-aware MPI, reading
  `decomposePar` cases (`processor*` directories) and writing them back.
- `fvOptions`/`fvConstraints` basics (sources, limits) and MRF.

## Later

- Heat transfer and buoyancy (`buoyantSimpleFoam`, `buoyantPimpleFoam`,
  Boussinesq variants).
- Compressible flow (`rhoSimpleFoam`, `rhoPimpleFoam`).
- Multiphase VOF (`interFoam`).
- Moving and dynamic meshes.
- Mixed precision (FP32 smoothers inside FP64 solves) for consumer GPUs,
  whose FP64 rate is low.
