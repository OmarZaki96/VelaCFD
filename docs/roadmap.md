# Roadmap

VelaCFD follows the OpenFOAM feature set, one solver family at a time, and
keeps every solver's results comparable with OpenFOAM's. Versions follow
[Semantic Versioning](https://semver.org/); before 1.0 a minor release may
change behaviour. Planned work is tracked in GitHub milestones; this page is
the overview.

## 0.1: incompressible flow (released 2026-12-03)

OpenFOAM case I/O ([io.md](io.md)), GPU finite-volume operators, LDU
matrices and the PCG, PBiCGStab, smoothSolver and GAMG solvers
([numerics.md](numerics.md)), and `velaSimple` and `velaPimple` (simpleFoam,
pimpleFoam, pisoFoam) with laminar, k-epsilon and k-omega SST. Validated
against OpenFOAM v1912 on cavity, pitzDaily and backwardFacingStep2D.

## 0.2: trust, speed and the everyday boundary conditions (released 2026-12-03)

The single `vela` command, which reads `application` from
`system/controlDict`. Notices for every setting that isn't applied exactly,
and refusals for anything that would change the answer. OpenFOAM comparison
gates with must-fail controls, and a determinism gate. GAMG and pressure-solve
speed work, the common inlet, outlet and freestream boundary conditions,
`CrankNicolson`, and the first function objects
([function-objects.md](function-objects.md)).

## 0.3: most of OpenFOAM's solver families (released 2026-12-07)

The work planned for 0.3 to 0.6 shipped together in 0.3.0. That covers
periodic and AMI patches, the RAS/LES/DES turbulence models, fvOptions and
MRF, multi-GPU decomposed runs, the compressible solvers (rhoSimpleFoam,
rhoPimpleFoam, rhoCentralFoam, sonicFoam, rhoPorousSimpleFoam), the VOF and
Euler-Euler multiphase solvers, heat transfer with radiation and multi-region
CHT, reacting flow, moving and overset meshes, and adaptive refinement. The
full list is in [CHANGELOG.md](../CHANGELOG.md#030---2026-12-07). `vela -help`
lists what a build supports.

## 0.4: utilities, particles and the rest of the solver families (released 2026-12-08)

Lagrangian particle tracking on the GPU (icoUncoupledKinematicParcelFoam,
DPMFoam, MPPICFoam), dsmcFoam, electrostaticFoam, fireFoam, chemFoam,
thermoFoam, rhoPimpleAdiabaticFoam, sonicLiquidFoam, boundaryFoam, dnsFoam,
shallowWaterFoam, phase change and turbulence in reacting Euler cases, rigid-body
mesh motion, and the case-setup utilities (`vela blockMesh`, `checkMesh`,
`decomposePar`, `reconstructPar`, `topoSet`, `mapFields` and more). The full
list is in [CHANGELOG.md](../CHANGELOG.md#040---2026-12-08).

## 0.5: optimisation, sprays, overset multiphase and parallel refinement (released 2026-12-10)

adjointOptimisationFoam, reactingParcelFoam, sprayFoam, potentialFreeSurfaceFoam
(also on moving meshes), compressibleMultiphaseInterFoam, overInterDyMFoam,
overBuoyantPimpleDyMFoam, rhoReactingBuoyantFoam, coldEngineFoam, mdFoam,
magneticFoam and mhdFoam; wall boiling and population balance in the reacting
Euler solvers; adaptive refinement in decomposed runs; more utilities
(reconstructParMesh, createZeroDirectory, chemkinToFoam, ...). The full list
is in [CHANGELOG.md](../CHANGELOG.md#050---2026-12-10).

## 0.6: films, engines, converters and coded input (released 2026-12-14)

cavitatingFoam, compressibleInterDyMFoam, XiEngineFoam, PDRFoam,
overRhoPimpleDyMFoam, overRhoSimpleFoam, rhoCentralDyMFoam and sonicDyMFoam;
surface films with evaporation in reactingParcelFoam and pyrolysis regions in
fireFoam; mesh importers and exporters for gmsh, Fluent, STAR-CD, ANSYS, KIVA
and more; `#codeStream` and the `coded` function object; expression
boundary conditions and setExprFields. The full list is in
[CHANGELOG.md](../CHANGELOG.md#060---2026-12-14), and every supported
application is listed in [features.md](features.md).

## 0.7: nearly all of v1912, and newer OpenFOAM cases (released 2026-12-22)

102 of v1912's 103 solver applications and 154 of its 158 utilities: the
rest of the Lagrangian solvers (coal, engineFoam, the moving-mesh
variants), chtMultiRegionTwoPhaseEulerFoam, compressibleInterFilmFoam,
the finite-area solvers, the adjoint optimisation loop with multi-point
runs, snappyHexMesh with layers and zones, and most remaining utilities.
Decomposed runs now cover the multiphase, Lagrangian, film and
finite-area families. Cases written for OpenFOAM v2412 and the
Foundation's v11 to v13 (`foamRun`, `foamMultiRun`, fvModels) are read
and run ([openfoam-versions.md](openfoam-versions.md)). The full list is
in [CHANGELOG.md](../CHANGELOG.md#070---2026-12-22).

## 0.8: ready-to-install builds and the remaining meshers (released 2026-12-23)

Ubuntu packages (CPU and CUDA), container images and a Windows `vela.exe`
([install.md](install.md)); the rest of OpenFOAM v1912's meshers (blockMesh
projection, snappyHexMesh cyclics, foamyHexMesh, foamyQuadMesh) and Vela's
poly-hexcore mesher; more OpenFOAM 13 modules (moving meshes, refiner,
solid displacement, zero-dimensional). The full list is in
[CHANGELOG.md](../CHANGELOG.md#080---2026-12-23).

## 0.9: newer OpenFOAM tutorials, safer memory (released 2026-12-25)

Tutorial-by-tutorial matching against OpenFOAM v2412 and OpenFOAM 13, listed
in [tutorial-compatibility.md](tutorial-compatibility.md): v2412 turbulence,
wall, cloud, heat-transfer, overset and adjoint (ISQP, topology) forms;
Foundation functions-module, VoF, wave and chemistry cases; OpenFOAM 14 case
syntax. Lower memory per cell, more work kept on the device, and fixes found
by AddressSanitizer and ThreadSanitizer runs. The full list is in
[CHANGELOG.md](../CHANGELOG.md#090---2026-12-25).

## 0.10: correct answers per version, OpenFOAM 13 multiphaseEuler (released 2026-12-27)

Audits of the turbulence, thermo, heat-transfer, boundary-condition and
restart forms against each OpenFOAM version, fixing the settings that ran
but gave a different answer. OpenFOAM 13's multiphaseEuler with its own
algorithm (population balances, wall boiling, reacting and stationary
phases), OpenFOAM 13 and 14 cases run from their own Allrun with only
VelaCFD, and more v2412 snappyHexMesh, decomposition and function-object
forms. The full list is in
[CHANGELOG.md](../CHANGELOG.md#0100---2026-12-27).

## 0.11: more correct answers per version, Windows zip back (released 2026-12-28)

The v2412/v2606 Crank-Nicolson fix and the boundary-condition audit across
every OpenFOAM version, more OpenFOAM 13/14 restart, VoF and RAS fixes, GPU
parcels reaching walls, poly-hexcore meshing from a snappyHexMeshDict, and
the Windows zip again. The full list is in
[CHANGELOG.md](../CHANGELOG.md#0110---2026-12-28).

## 0.12: crashes and lost fixes, parallel snappyHexMesh (released 2026-12-30)

The 0.11.0 known issues, restarts that came out wrong, fixes lost in an
earlier merge, GPU rounding in clouds, rhoCentralFoam, the TVD limiter and
fieldAverage, four crashes, `snappyHexMesh -parallel` meshing on each
processor and refinement per processor. The full list, and the known issues
that 0.12.1 fixes, are in
[CHANGELOG.md](../CHANGELOG.md#0120---2026-12-30).

## 0.12.1: the 0.12.0 known issues (released 2026-12-31)

Fixes for the silent wrong results listed as 0.12.0's known issues, and
more found by the tutorial and settings sweeps: about 180 entries. The
known issues that wait for 0.13 are in
[install.md](install.md#known-issues-in-0121), and the full list of fixes in
[CHANGELOG.md](../CHANGELOG.md#0121---2026-12-31).

## Where things stand (0.12.1)

- **OpenFOAM v1912:** `vela` runs all 103 solver applications and 157 of
  the 158 utilities (`surfaceBooleanFeatures` is the one left). 345 of 393
  tutorials match OpenFOAM, and each has a CI gate. Most of the other 48
  are mesh-only, or v1912 itself can't run them. The full list is in
  [features.md](features.md) and
  [tutorial-compatibility.md](tutorial-compatibility.md).
- **Newer OpenFOAM:** cases written for v2412 and for the Foundation's
  v11 to v14 are read and follow that version's formulas
  ([openfoam-versions.md](openfoam-versions.md)). 386 of 559 v2412
  tutorials, 218 of 265 OpenFOAM 13 tutorials and, in early support, 138 of
  280 OpenFOAM 14 and 74 of 147 v2606 tutorials match.
- **Meshers:** blockMesh, snappyHexMesh and the other v1912 meshers, plus
  VelaCFD's own. These are `polyDualMesh`, the poly-hexcore mesher (experimental,
  [poly-hexcore-guide.md](poly-hexcore-guide.md)), `delaunayMesh` (tetrahedra with
  prism layers) and `surfaceWrap` for dirty CAD ([meshing.md](meshing.md)).
- **Installing:** Ubuntu packages (CPU and CUDA), container images and a
  CPU-only Windows zip ([install.md](install.md)).

## Next

- **Correct answers first.** The model and boundary-condition audits for v2412,
  OpenFOAM 13 and OpenFOAM 14 keep finding settings that ran but gave a
  different answer. These fixes go out in the next release as soon as they
  land. Each fix either matches OpenFOAM or refuses the setting by name.
- **Newer-version tutorials.** Close the remaining v2412, OpenFOAM 13 and
  OpenFOAM 14 tutorial gaps that
  [tutorial-compatibility.md](tutorial-compatibility.md) lists as running with
  differences, refused or coming.
- **The rest of v1912:** `surfaceBooleanFeatures`, more spray breakup and
  atomisation models (KHRT, TAB, liquid cores), and the last
  `rhoCentralFoam` difference, next to the axis of the warped wedge in
  biconic25-55Run35.
- **Meshing:** take the poly-hexcore mesher out of experimental (quality
  fixes, and the GPU paths for octree refinement, projection, quality checks
  and smoothing). Make the wrapped motorBike solve on tetrahedra.
- **Speed:** one benchmark of VelaCFD, OpenFOAM and the other GPU codes
  together once development settles, and benchmarks against OpenFOAM on
  all cores of a CPU node.
- **Platforms:** a GPU (CUDA) build and MPI for Windows.

## 1.0

VelaCFD 1.0 means you can rely on it for real work: it gives OpenFOAM's
answers, or says plainly what it can't do, and later 1.x releases won't
break your cases. 1.0 ships when all of these hold:

1. **Two releases in a row with no new silent wrong results.** A silent
   wrong result is a case that ran without a warning and gave a different
   answer from the OpenFOAM version it was written for. Each release's
   record is in [silent-results.md](maintainers/silent-results.md).
2. **The large pieces of work in progress have landed**, mainly adaptive
   mesh refinement, parallel snappyHexMesh and lower memory use per cell.
3. **The GPU build is checked as regularly as the CPU build.** Today CI
   compiles the CUDA code on every change, and the OpenFOAM gates run on
   real GPUs when started by hand. For 1.0 the gates run on a GPU on a
   fixed schedule and before every release.
4. **A full benchmark** of VelaCFD against OpenFOAM and the other GPU
   solvers, on the same cases and hardware, is published.
5. **Stable settings and commands.** What 1.x keeps working is listed in
   [stability.md](stability.md), separately from what is experimental or
   meant for debugging.

Until then, 0.x releases keep coming as work lands.

## Release cadence

A minor release is cut when a meaningful batch of work has landed on
`main`, roughly every one to two days while development is this active, and
a patch release when fixes for wrong results land. Each release's notes open
with a highlights summary grouped by area, and the detailed entries come
from the `changelog.d/` fragments (see
[releasing.md](maintainers/releasing.md)).
