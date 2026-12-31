# Installing VelaCFD

VelaCFD is a single executable, `vela`. Pick one of the ways below; all
of them give the same `vela` as a build from source (see the
[README](../README.md#building)).

> **Tested for 0.9.0:** the CPU `.deb` is installed and runs the icoFoam
> cavity with the same fields as a source build. The CUDA `.deb` is installed on an
> NVIDIA A100 and gives solver output identical, line for line, to a source build on
> pitzDailyLaminar, at about 1M cells and on a small mesh. The Windows zip runs
> the cavity on Windows (GitHub's `windows-latest` runner) with the same fields as Linux,
> and every release repeats that check. The images only start `vela -help`.
> Please report problems on the
> [issue tracker](https://github.com/OmarZaki96/VelaCFD/issues).

## Known issues in 0.12.0

The 0.12.0 release has no Windows zip: it failed to build (a path type that
only Windows rejects). 0.12.1 has one; until then use 0.11.0's zip or the
Linux packages.

Each of these gives a wrong result without a warning, unless it says
otherwise. All but the last group are also in 0.11.0 and earlier. The fixes
are written and checked against OpenFOAM, and go into 0.12.1.

**Most likely to matter**

- A run that blows up keeps going to the end with NaN fields (reacting cases
  with JANAF thermo show T stuck at its upper limit), where OpenFOAM stops
  with a floating point exception. Chemistry that diverges likewise continues
  where OpenFOAM stops with "Singular matrix". Workaround: watch the residuals;
  tighten the chemistry `relTol`/`absTol`.
- v2412/v2606 `rhoSimpleFoam`, `rhoPimpleFoam`, `sonicFoam` and `reactingFoam`
  with MRF zones leave out the MRF pressure-work term in the energy equation.
  Temperatures can be far off (100 K in a fan case).
- fireFoam (all versions): a wall with `externalWallHeatFluxTemperature` or
  `externalTemperature` outside a pyrolysis region keeps its starting
  temperature.
- `select <name>;` in fvSchemes/fvSolution (v1912, v2412, OpenFOAM 13) is
  ignored (pitzDaily k 98% off).
- `writeObjects` skips vector fields such as U, with a wrong "not a field"
  notice.
- In decomposed runs, the expression functions `sum`, `average`, `min`,
  `max`, `weightAverage`, `weightSum` and remote variables (`name{patch}`)
  in expression conditions, PatchFunction1 expressions, `exprField` and
  expression fvOptions use only each processor's own faces (NaN when a
  processor has none). `pos()`, `area()` and the area weights also read the
  wrong faces with processor or cyclic patches, even serially with cyclics
  (14% off). Workaround: run serially without cyclics.

**Restarts** (a run continued from a written time differs from an
uninterrupted one; workaround: don't restart, or restart from time 0)

- OpenFOAM 13/14 incompressibleFluid and multicomponentFluid restarted with
  `backward` from files without old time levels (`U_0`, `k_0`, ...), for
  example after switching from Euler: the first step is wrong (3-18% in the
  cavity, far more in a flame). Workaround: run one Euler step first.

- `fixedFluxPressure`/`fixedFluxExtrapolatedPressure` walls, all versions (up
  to 3% after one step).
- Transient solid displacement (`d2dt2 Euler`), all versions: the velocity is
  lost (plateHole 42%).
- OpenFOAM 13/14: MRF (rhoUf/Uf not used, up to 3.5% in U), buoyant cases with
  an incompressible equation of state (p moved to the reference level),
  `fanPressureJump`, backward time stepping with function-object fields,
  incompressibleMultiphaseVoF with a moving flow (3e-2), solidDisplacement.
- v2412/v2606 thermalBaffle regions (baffle Q dropped) and
  `externalWallHeatFluxTemperature` with relaxation; v2412 solidFoam on a
  moving mesh; fireFoam pyrolysis panels; `displacementSBRStress` motion.
- interFoam family on a moving mesh with `correctPhi no` and moving walls
  (about 6% in U); multiphaseInterFoam/interIsoFoam and scalarTransport with
  Crank-Nicolson; contact angles with `limit alpha`.
- v1912/v2412/v2606 reactingParcelFoam (and probably coalChemistryFoam)
  restarted with `backward`: rho_0 is read and the species' `_0` files are
  ignored (U up to 50% off in the first step).
- rhoPimpleFoam/buoyantPimpleFoam with `backward`, restarted from a run of
  one time step: dp/dt starts at zero (6% in a buoyant room).
- v1912 restarts: scalarTransport with `backward` (s 5.6%),
  solidEquilibriumDisplacementFoam (up to 3x), and interfaceTracking free
  surfaces (9e-3; a `backward` restart without U_0 crashes).
- Decomposed restarts with `meanVelocityForce` or
  `directionalPressureGradient` restart the gradient from its initial value.
  Decomposed OpenFOAM 13 MRF restarts stop. Workaround: restart serially.

**Settings that are read differently from OpenFOAM**

- OpenFOAM 13/14 relaxation factors: steady cases look up `UFinal`; transient
  pressure relaxation with several outer correctors uses the Final factor for
  the whole last outer iteration. Workaround: one factor for all, or matching
  `<name>Final` entries.
- v2412 `finalOnLastPimpleIterOnly` is applied only by pimpleFoam, and
  `ddtCorr false` is ignored in pimpleFoam and kinematicParcelFoam.
- OpenFOAM 13/14 `laplacianSchemes` under those versions' own names (such as
  `laplacian(interpolate(nuEff),U)`) are not found, so the default is used.
- OpenFOAM 13 turbulence coefficients that OpenFOAM 13 ignores (LES Ck/Ce,
  kOmegaSST, buoyantKEpsilon) are used; combustion coefficients written
  without a `<model>Coeffs` dictionary are ignored; OpenFOAM 14 cases with
  both `EDC {}` and `EDCCoeffs {}` use the second.
- OpenFOAM 13/14: `fvConstraints`/`fvModels` are read from both constant/ and
  system/; `limitPressure` in steady buoyant fluid is ignored; the
  multiphaseEuler `p_rgh` field relaxation factor is ignored; function
  objects with `adjustableRunTime` don't limit the time step;
  `timeVaryingMappedFixedValue` ignores `fieldTable`/`dataDir`/`sample`.
- ESI fvSchemes geometry methods other than `basic` are treated as `basic`;
  v2412 `fixedJump` relax/minJump and fan mode, SpalartAllmaras ft2, and LES
  `Ce` in the LES dictionary are ignored.
- fvOptions with a `cellZones (...)` list use only `cellZone`; clouds ignore
  RanzMarshall a/b/m/n, `UrMax` and the `cumulative` distribution; the
  pressure function object ignores `hydrostaticMode`; fieldAverage ignores
  `periodicRestart`.
- `limitVelocity` doesn't re-evaluate the U boundary conditions;
  `limitTemperature` also clamps fixed-value patches; scalarTransport takes
  its time scheme from `ddt(U)`; vorticity/enstrophy use the `grad(U)` scheme
  instead of `curl(U)`.

**Reacting flows and fires (OpenFOAM 13/14 unless noted)**

- Fires with `semiImplicit yes` (k up to 56% off) or `combustionModel
  diffusion`; `active no` in combustionProperties turns the reactions off,
  where OpenFOAM keeps burning; fires without `hydrostaticInitialisation`;
  `adjustTimeStep` limited twice per step; SIMPLErho and species Final
  relaxation not followed.
- multicomponentFluid with gravity and heRhoThermo diffuses species with the
  viscosity (up to 4%); with radiation the flame's heat release is left out of
  the emission when `EhrrCoeff` is not 0 (24%); `consistent`/`transonic`
  ignored; with `sensibleInternalEnergy`, diffusivity and pressure work are
  slightly off.
- EDC v2016 limits; ISAT with `adjustTimeStep` or LTS (v1912/v2412); XiFluid
  `limitTemperature` with a phase, and equilibrium Xi with Gulder (Xi stays 1);
  OpenFOAM 14 cases with OpenFOAM 13's `chemistryType { solver ...; }`.
- rhoReactingBuoyantFoam runs constant/radiationProperties, which OpenFOAM's
  solver doesn't; reactingFoam with the `radiation` fvOption and heated walls
  (1.6%); solarLoad with a fixed sun starting after t=0, and v2412 gridUp.

**Parallel runs**

- OpenFOAM 13/14 `meanVelocityForce` on several processors (nut 11% off next
  to processor boundaries); bounded turbulence fields at processor boundaries
  (0.1%); multiphaseEuler with `pRefCell`/`pRefPoint`; potentialFoam with a
  reference cell; v2606 multi-material solids (anisotropic solids usually stop;
  isotropic ones give the serial answer).

**Meshing**

- snappyHexMesh with curvature refinement (min level below max level): a ray
  that hits two surfaces of different levels can refine one or two cells
  more than OpenFOAM does (v1912 and v2412, serial and parallel).

- snappyHexMesh merges free-standing zone baffles next to analytic surfaces
  (searchableBox, cylinder, ...) that OpenFOAM keeps.

- v2412/v2606 chtMultiRegionFoam ignored a solid region's energy
  relaxationFactors with one outer corrector (solid T about 1 K off).

- OpenFOAM 13/14 multiphaseEuler with IATE ignored kappai's `sources`
  (phase-change growth, wall-boiling nucleation): about 3e-2 off.

- v2412 overBuoyantPimpleDyMFoam (closed domains, overset) on more than one
  processor: pressure drifts at processor cuts through hole cells (U about
  6e-3 off). New in 0.12.0.

**Mesh changes (OpenFOAM 13/14)**

- Adaptive refinement with `backward` time stepping (all versions, serial
  and decomposed) is about 5% off in U on every refining step. Workaround:
  Euler.
- Adaptive refinement with `CrankNicolson`: the step that refines runs as
  an Euler step (U up to 40% off).
- Adaptive refinement with `backward` and a turbulence model: k and epsilon
  take a first-order step at each mesh change (k about 4% off).
- A run restarted from a refined mesh with fieldAverage stops at the next
  refinement.
- Adaptive refinement with `backward`, restarted at a time whose first step
  refines: turbulence fields lose their restart old levels (k about 7% off).
- Compressible solvers with `CrankNicolson` on a moving mesh lose part of
  their time-scheme state on a restart (U about 1e-2 off OpenFOAM's restart).
- OpenFOAM 13/14 compressible cases (fluid, multicomponentFluid, XiFluid,
  foamMultiRun fluid regions) restarted on a moving mesh with correctPhi:
  T up to about 1 K and U up to 15% off OpenFOAM's restart.
- Adaptive refinement with a contact-angle wall (interFoam family): U about
  1e-2 off near the contact line after each refinement.
- OpenFOAM 13 shockFluid with the meshToMesh topology changer, decomposed,
  departs near processor boundaries after a swap (p 2.3 Pa, U 6e-3).
  Workaround: run it serially. (No fix yet.)
- Compressible `fluid` cases with the meshToMesh topology changer and
  `correctPhi no` are off after a mesh swap (0.75 K in a small test).
  Workaround: `correctPhi yes`.
- The refiner next to non-conformal couples on a non-moving mesh (U about 2%,
  and wall-function epsilon up to 55%); the refiner with `correctPhi no`
  (workaround: `correctPhi yes`).

**Refused although OpenFOAM runs them**

- OpenFOAM 13/14 spray clouds can't restart from OpenFOAM's own output
  ("lagrangian/cloud/user not found"); VelaCFD's own output restarts.

- Decomposed OpenFOAM 13/14 radiation cases where a processor has no face of
  some wall or opening stop with "a non-uniform emissivity". Workaround: run
  serially or decompose differently.

**Inputs OpenFOAM refuses but VelaCFD runs**

- Linear solvers that don't suit the matrix (DILU for p, PCG for U); a
  non-planar `symmetryPlane` patch; incompressibleMultiphaseVoF with
  `interfaceCompression` in `div(phi,alpha)`; reacting inputs with missing
  species or unordered thermo temperatures; v1912's `patchPostProcessing` in
  v2412 cases.

**Smaller**

- fvDOM and P1 radiation write their ray and G conditions without
  refValue/valueFraction, and v1912 `wallHeatFlux` is zero on inlets and
  outlets (wall values and the .dat file are right).

- `codedFixedValue`/`codedMixed` code that depends on time is up to 0.5% off
  from the second step (all versions); v2412's decomposePar of a coded case
  stops unless OpenFOAM compiled the code first.
- With a relaxed pressure, the face values on jump cyclics
  (`porousBafflePressure`, `fan`, `fixedJump`, `uniformJump`) differ from
  OpenFOAM's, so `surfaceFieldValue` output on them can be wrong (2x on a
  filter baffle); the cell fields are right. The written jump is the file's
  value, not the current one.
- nonNewtonianIcoFoam writes the end-of-step nu (the flow is right);
  kinematicParcelFoam writes no cloud-function output; liquidEvaporation
  ignores `condensation yes`; localInteraction acts on symmetry and cyclic
  patches without `patchType`; OpenFOAM 13 `pRefPoint` on a face shifts p by
  a constant; starts with zero epsilon/omega differ for the first steps;
  dynamicKEqn and thermal wall functions use the previous step's viscosity.

**New in 0.12.0**

- Decomposed OpenFOAM 13/14 restarts with moving non-conformal couples and
  `correctPhi no` (U 6e-5). Workaround: `correctPhi yes`, or restart serially.

**GPU builds only**

- twoPhaseEulerFoam with Lamb virtual mass: U.water is 4e-3 off OpenFOAM in
  bubbleColumnDragG (0.9.0 to 0.12.0). Workaround: the CPU package.

## Known issues in 0.11.0

These give a wrong result without a warning in 0.11.0 and every earlier
release. Their fixes are in testing for the next release:

- OpenFOAM 13/14 compressible and buoyant cases with `CrankNicolson`: up to
  1e-1 off ([PR 681](https://github.com/OmarZaki96/VelaCFD/pull/681)).
- k-epsilon and k-omega SST on 2 or more processes: off next to processor
  boundaries, by 1e-4 and 1.5e-3
  ([PR 677](https://github.com/OmarZaki96/VelaCFD/pull/677)).
- Restarts of multi-region heat-transfer cases
  ([PR 684](https://github.com/OmarZaki96/VelaCFD/pull/684)):
  - v1912, v2412 and v2606 chtMultiRegionFoam and chtMultiRegionSimpleFoam
    move a restarted fluid region's pressure to `pRefValue`, which OpenFOAM
    doesn't (snappyMultiRegionHeater: U 2.6e-2 off).
  - v2412 and v2606 chtMultiRegionFoam with `pressureInletOutletVelocity` and
    kOmegaSST start with nut 1.5e-3 off on inflow faces.
  - Coupled walls with `thicknessLayers`/`kappaLayers` misread the form
    OpenFOAM writes back (`List<scalar> 1(0.003)`), which every restart and
    every decomposed case contains (wall T 4.7e-4 K off).
  - `directionalPressureGradientExplicitSource` and `meanVelocityForce` in a
    region re-read the saved gradient on a restart, where OpenFOAM starts
    from the initial one (windshieldCondensation: cabin U 27% off).
- v2412 and v2606 solar-load and view-factor walls with `thermalInertia` use
  the wrong wall temperature in the first step after a restart.
- **CUDA package only** ([PR 734](https://github.com/OmarZaki96/VelaCFD/pull/734)).
  CPU builds are not affected:
  - Particle clouds can put a parcel that sits exactly on a face into the
    wrong cell. How far off that gets depends on the case. v2412 DPMFoam
    Goldschmidt was 155% off in U.air after 5 steps, and v2412
    simplifiedSiwek was 4e-2 off in H2O. This affects every release with
    GPU clouds. Use the CPU package for Lagrangian cases until the fix is
    released.
  - v2412 sprayFoam cases with cloud-number function objects
    (`ReynoldsNumber`, `WeberNumber`, `NusseltNumber`, `HeatTransferCoeff`,
    `particleDose`) stop at the first cloud step with a "device-only kernel"
    error (0.8.0 to 0.11.0).
  - adjointOptimisationFoam, the `advectionDiffusion` and `Poisson`
    wall-distance methods, v2412 overRhoSimpleFoam and TDAC with local time
    stepping can crash on the GPU, because host code reads GPU memory
    ([PR 723](https://github.com/OmarZaki96/VelaCFD/pull/723)). Use the
    CPU package for these until the fix is released.

## Linux package (Ubuntu 24.04)

From 0.8.0, each [release](https://github.com/OmarZaki96/VelaCFD/releases) has two packages, built on Ubuntu 24.04 for x86-64:

| Package | Runs on | Needs |
|---|---|---|
| `velacfd-<version>-linux-x86_64-cuda.deb` | NVIDIA GPUs (A100, H100, RTX 30xx/40xx) | an NVIDIA driver for CUDA 12; no CUDA toolkit |
| `velacfd-<version>-linux-x86_64-cpu.deb` | any x86-64 CPU (OpenMP) | nothing |

```bash
sudo apt install ./velacfd-0.11.0-linux-x86_64-cuda.deb
vela -help
```

`apt` installs what `vela` links to (OpenMP, zlib, Open MPI, Scotch). The
two packages replace each other; both install `/usr/bin/vela`, the
documentation in `/usr/share/doc/velacfd` and the OpenFOAM run environment
in `/usr/share/velacfd/openfoam-env` (`source
/usr/share/velacfd/openfoam-env/etc/bashrc` runs OpenFOAM tutorial
scripts unchanged, see [openfoam-env.md](openfoam-env.md)).

The same files are also published as `.tar.gz` archives (`bin/vela` and
`share/doc/velacfd`) for other distributions: unpack anywhere and put
`bin` on `PATH`. They need the shared libraries listed above.

## Container image

From 0.8.0, each release publishes `ghcr.io/omarzaki96/velacfd:<version>-cuda`
and `:<version>-cpu` (and `latest-cuda`, `latest-cpu`).

```bash
# NVIDIA GPU (needs the NVIDIA Container Toolkit on the host)
docker run --rm --gpus all --user "$(id -u):$(id -g)" -v "$PWD:/case" \
    ghcr.io/omarzaki96/velacfd:latest-cuda -case /case

# CPU
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/case" \
    ghcr.io/omarzaki96/velacfd:latest-cpu -case /case
```

The image's entry point is `vela`, so anything after the image name is
passed to it: `... velacfd:latest-cpu blockMesh -case /case` runs the blockMesh
utility. `--user` makes the results on the mounted case yours. Decomposed
runs work inside one container: `--entrypoint mpirun ... velacfd:latest-cuda
-np 2 vela -parallel -case /case`.

To build the images yourself, from the repository root:

```bash
docker build -f packaging/docker/Dockerfile.cuda -t velacfd:cuda .
docker build -f packaging/docker/Dockerfile.cpu -t velacfd:cpu .
```

## Building packages from source

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DVELA_BUILD_TESTS=OFF \
      -DVELA_INSTALL_SOLVER_EXECUTABLES=OFF -DCMAKE_SKIP_INSTALL_ALL_DEPENDENCY=ON
cmake --build build -j --target vela_cli
cd build && cpack -G "TGZ;DEB"
```

Packages leave out the per-solver executables (`velaSimple`, ...): `vela`
runs every solver from `application` in `system/controlDict`.

## Windows

Each release from 0.8.0 except 0.10.0 has `velacfd-<version>-windows-x86_64-cpu.zip`: unzip
it and run `bin\vela.exe` from a case directory, as on Linux. It is one
self-contained executable (no DLLs or runtime to install) and runs on the CPU
with OpenMP threads. Compared with the Linux build it leaves out:

- the GPU backend (use the CUDA package or image under WSL 2 for an NVIDIA GPU),
- MPI, so decomposed cases run with `vela -parallel` only under WSL 2,
- `#codeStream` and `coded` entries, which compile a library at run time.

Results are the same as the Linux build's: the binary is cross-compiled with
MinGW-w64 and CI checks the icoFoam cavity against the Linux result.

To build it yourself on Linux:

```bash
sudo apt-get install g++-mingw-w64-x86-64-posix libz-mingw-w64-dev
cmake -S . -B build-win -DCMAKE_TOOLCHAIN_FILE=packaging/windows/mingw-w64.cmake \
      -DCMAKE_BUILD_TYPE=Release -DVELA_ENABLE_CUDA=OFF -DVELA_ENABLE_MPI=OFF \
      -DVELA_BUILD_TESTS=OFF -DVELA_INSTALL_SOLVER_EXECUTABLES=OFF \
      -DCMAKE_SKIP_INSTALL_ALL_DEPENDENCY=ON
cmake --build build-win -j --target vela_cli
cd build-win && cpack
```
