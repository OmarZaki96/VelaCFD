# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.8.0] - 2026-12-23

### Highlights

- **Install without building:** this is the first release with ready-to-install builds. It has Ubuntu 24.04 packages (`.deb` and `.tar.gz`, CPU or NVIDIA CUDA), container images at `ghcr.io/omarzaki96/velacfd:0.8.0-cpu` and `:0.8.0-cuda`, and a self-contained Windows `vela.exe` (CPU, OpenMP); see [docs/install.md](docs/install.md). How far each one has been tested:
  - **CPU `.deb`:** installed and run on the icoFoam cavity.
  - **CUDA package and image:** built, and the image's `vela -help` is run in the release workflow, but they have **not yet been run on a real GPU**.
  - **Windows zip:** the release workflow runs the cavity under Wine and checks it is byte-identical to the Linux package. It has **not been run on a real Windows machine**.
  - **Container images:** built and started (`vela -help`) by the release workflow, with no case run in them yet.
- **Meshers:** the remaining OpenFOAM v1912 meshers.
  - blockMesh projects edges and faces onto geometry, merges patch pairs and reads named blocks.
  - snappyHexMesh adds cyclics, distance shells, region limits and existing patches.
  - `foamyHexMesh` and `foamyQuadMesh` are Vela's own algorithms.
  - The poly-hexcore mesher gains box cells, thin sheets, quality and speed work, and cfMesh-style tools with surfaceWrap.
- **OpenFOAM 13 modules:** moving meshes, the refiner and mesh-to-mesh topology changes, solid displacement, zero-dimensional runs, multi-cycle XiFluid ignition, reverseBurner heat transfer, compressible VoF turbulence damping and porosityForce, and clouds with films in multicomponentFluid regions.
- **Utilities and function objects:** redistributePar between processor counts, parallel renumberMesh, v2412 multiFieldValue, cellCentre sample sets, and thermocouple probes with OpenFOAM's adaptive ODE steps.
- **Lagrangian and adjoint:** v2412 Tomiyama drag, FreezeParticles and solvePrimaryRegion. adjointOptimisationFoam runs decomposed, continues v1912 BFGS optimisations and no longer has a start-up race on its control points.
- **Speed:** GAMG levels are reused when a moving mesh leaves them unchanged.
- **CI:** each gate job's cache line counts only its own replays, and a stuck Ubuntu mirror times out instead of holding a runner for two hours.

### Added

- `adjointOptimisationFoam` runs decomposed (`-parallel`) and continues a
  v1912 shape optimisation from a time with `uniform/updateMethodDict` (the
  `BFGS-continuation` tutorial): mesh points, parametric coordinates and
  the BFGS/SR1/DBFGS/conjugate-gradient state are read, and every cycle
  writes that state per processor in v1912's layout. Matches OpenFOAM v1912
  `-parallel` over both phases to 1e-12 (gate `adjointParallel`).
- `vela blockMesh` supports `mergePatchPairs` (integral sliding-interface coupling of non-matching block faces), identical to OpenFOAM v1912 on the LBend and iobasin tutorials.
- `vela blockMesh` reads named vertices and blocks (`name v0 (0 0 0)`, `name b0 hex ...`) and `(block face)` patch faces, and stops when a patch reuses a face that already belongs to a patch, as OpenFOAM v1912 does.
- `vela blockMesh` projects onto `plate` and `extrudedCircle` geometry and onto several surfaces at once, and reads `projectCurve` edges; every v1912 tutorial blockMeshDict (290, pipe included) now gives OpenFOAM's mesh.
- `vela blockMesh` projects block faces onto sphere and cylinder geometry (and vertices onto cylinder end caps), with OpenFOAM v1912's iterative edge and face projection; the sphere, sphere7 and sphere7ProjectedEdges tutorials are bit-identical.
- `vela blockMesh` projects vertices and edges onto `triSurfaceMesh` geometry (OBJ/STL in constant/geometry); both aerofoilNACA0012 tutorials are bit-identical to OpenFOAM v1912.
- `vela surfaceToFMS` and `vela FMSToSurface`, matching OpenFOAM v2412's cfMesh tools byte for byte, and `vela cartesian2DMesh`, which reads cfMesh's `meshDict` and builds an equivalent 2-D mesh with the poly-hexcore mesher (boundary refinement and layers), for the v2412 adjoint topology-optimisation tutorials.
- `vela collapseEdges` collapses faces (`-collapseFaces`,
  `-collapseFaceSet`) with mesh-quality control (`controlMeshQuality`),
  reads meshes in time directories (`-latestTime`, `-time`) and keeps zones,
  matching OpenFOAM v1912 on the foamyHexMesh tutorials' collapse steps.
- `vela delaunayMesh`: Vela's own tetrahedral mesher. It fills the space inside an odd number of closed surfaces (a domain box around a body, a pipe, ...) with tetrahedra by conforming Delaunay tetrahedralisation (exact predicates), with surface regions as patches, sizes that grow from the surfaces and from refinement boxes and spheres to the cell size (`grading`, `refinementRegions`), sliver removal, edge/face flips and point smoothing (docs/delaunay-mesh.md).
- `vela foamyHexMesh` meshes zone surfaces (`meshableSide both` with a
  `faceZone`, optional `cellZone` and `cellZoneInside`) and writes the
  faceZones and cellZones by OpenFOAM's rules; porousSimpleFoam's
  straightDuctImplicit tutorial now meshes and passes checkMesh.
- `vela foamyHexMesh`: a 3-D conformal Voronoi mesher reading OpenFOAM's
  `system/foamyHexMeshDict` (Vela's own algorithm: protecting-ball surface
  sampling, Lloyd smoothing, exact Delaunay predicates, quality repair).
  The v1912 blob, flange and simpleShapes tutorials mesh and pass
  OpenFOAM's checkMesh, which OpenFOAM's own meshes of them fail.
- `vela foamyQuadMesh`: a 2-D conformal Voronoi mesher reading OpenFOAM's
  `system/foamyQuadMeshDict` (Vela's own algorithm with exact Delaunay
  predicates). The v1912 square, jaggedBoundary and OpenCFD tutorials mesh
  and pass OpenFOAM's checkMesh with better quality than OpenFOAM's version.
- OpenFOAM v2412 `multiFieldValue` function object, and `writeToFile no` for function-object tables.
- OpenFOAM 13 `compressible::VoFTurbulenceDamping` in `compressibleVoF` cases (the compressibleVoF damBreak tutorial): the interface turbulence damping with each phase's density and viscosity, matching OpenFOAM 13 to 2e-12 (gate `foundationCompressibleVoF`, new damping case).
- OpenFOAM 13 `compressibleVoF` cases run with a `porosityForce` fvModel
  (the mixture density and viscosity in the resistance), as in the
  `compressibleVoF/angledDuct` tutorial.
- OpenFOAM 13 `foamMultiRun` film cases with clouds: the `clouds` fvModel in a `multicomponentFluid` region (uncoupled `reactingCloud`) and the cloud/film transfer (`cloudFilmTransfer` absorb or bounce, film `filmCloudTransfer` sources in alpha, U, he and the film pressure). OpenFOAM 13 `reactingLookupTableInjection`. Gate `foundationFilmClouds`.
- OpenFOAM 13 film `ejection` model `dripping` in `filmCloudTransfer` (film drips into the region's cloud), checked in gate `foundationFilmClouds`.
- OpenFOAM 13 `cloudFilmTransfer` interactionType `splashBai` (OpenFOAM 13's random draws and splash directions), checked in gate `foundationFilmClouds`.
- OpenFOAM 13 coupled clouds in `multicomponentFluid` regions (explicit mass, momentum, species and energy sources) and `#includeModel clouds`; multiRegion/film hotBoxes, splashPanel, cylinder and cylinderDripping run and match OpenFOAM 13.
- OpenFOAM 13's `meshToMesh` topology changer in `incompressibleFluid` (movingCone): the mesh is swapped for stored meshes at the listed times (with `repeat` or `cycle`), fields mapped by volume and face intersection as OpenFOAM 13 maps them, and the time step lands on the swaps; movingCone matches OpenFOAM 13 through its six swaps (gate `foundationMeshToMesh`).
- OpenFOAM 13 `movingMesh` solver module cases (the SnakeRiverCanyon tutorial) run as moveDynamicMesh; surface geometry is read from `constant/geometry` with the `triSurface` type; gate foundationMovingMesh.
- OpenFOAM 13's `refiner` topology changer with its own rules (cell-value candidates, buffer layers before refining, no refinement on a run's first step, unrefinement of split points with no candidate cell, Uf re-interpolated on the faces a change touched), matching OpenFOAM 13 to 1e-11 on a 3-D dam break; gate `foundationRefiner`.
- OpenFOAM 13 `solidBody` movers together with the `refiner` topology changer (incompressibleVoF): the mesh is refined at its moved points and the motion carries on from the new mesh; sloshingTank3D3DoF matches OpenFOAM 13 to 2e-10.
- OpenFOAM 13 `rigidBodyMotion` movers (one moving body) together with the `refiner` topology changer: new points take their initial positions and weights as OpenFOAM 13's rigidBodyMeshMotion::topoChange gives them, points of weight zero keep the displacement of their hexRef8 master point, and the body continues from its state; floatingObject matches OpenFOAM 13 to 2e-9 over 5 refining steps, and the gate floats a cube in the refined dam break.
- OpenFOAM 13 multi-region heat transfer forms of the multiRegion/CHT/reverseBurner tutorial: `nonUnityLewisEddyDiffusivity` (species diffusion with `Sct`, enthalpy flux of the species), `externalTemperature` walls, the `fixedTemperature` fvConstraint's `fraction`, Arrhenius `Ea` and the `hr`, `cSt` and `cP` units. Gate `foundationReverseBurner`.
- OpenFOAM 13 `solidDisplacement` solver module cases (the plateHole and beamEndLoad tutorials) run as solidDisplacementFoam with OpenFOAM 13's physicalProperties, PIMPLE controls, single D solve per step, steady acceleration factor and solid-energy thermal stress; gate foundationSolidDisplacement.
- OpenFOAM 13 XiFluid: `inhomogeneousEGRMixture` (exhaust gas fraction `egr`) and the `multiCycleConstantbXiIgnition` fvModel with its per-cycle reset, on static meshes.
- OpenFOAM 13 `zeroDimensionalFixedPressure` (fvModel and fvConstraint) in multicomponentFluid cases, and the `adjustTimeStepToChemistry` function object (`#includeFunc adjustTimeStepToChemistry`), matching OpenFOAM 13 to round-off (gate `foundationZeroDimensional`).
- Ready-to-install builds (docs/install.md): `cpack` makes a `.deb` and a `.tar.gz` of `vela` (CPU or CUDA; packages leave out the per-solver executables, `VELA_INSTALL_SOLVER_EXECUTABLES`), `packaging/docker/` has CPU and CUDA container images, and the Release workflow attaches both packages to each release and pushes the images to `ghcr.io/omarzaki96/velacfd`.
- Windows build: `packaging/windows/mingw-w64.cmake` cross-compiles a self-contained CPU `vela.exe` (OpenMP, no MPI; `coded` entries are refused), and the Release workflow attaches `velacfd-<version>-windows-x86_64-cpu.zip` after checking the icoFoam cavity against the Linux build under Wine.
- OpenFOAM v2412 `TomiyamaDrag` particle force, `FreezeParticles` cloud function and kinematicParcelFoam's `solvePrimaryRegion`: the particleDrag tutorial runs and matches v2412.
- `vela polyHexcoreMesh`: sphere, box and cylinder geometry (and their searchable* names) and searchableSurfaceCollection mesh as walls when listed under refinement surfaces; refinement surface and region keys may be regular expressions; `domain { patches { zMin { name ground; type wall; } } }` names and types the sides of the box. Both iglooWithFridges tutorials mesh.
- `vela polyHexcoreMesh` takes box-shaped background cells, `domain { cellSize (hx hy hz); }`, as a blockMesh box with different spacings per axis gives (turbineSiting: 113k cells in 12 s, the actuator-disk cell sets match snappyHexMesh's, and the probed velocities agree within 0.5 m/s except in the second turbine's near wake). Prism layers grow in the stretched coordinates (thickness relative to the cell extent along the wall normal).
- `vela polyHexcoreMesh`: gap refinement in refinement regions (`gapLevel (n min max)`, `gapMode mixed|inside|outside`), as in snappyHexMesh.
- `vela redistributePar` redistributes a decomposed case to another processor count (v1912's mode without `-decompose`/`-reconstruct`: next time, empty meshes, `-cellDist`, fvMeshDistribute's cell order), and `-reconstruct` follows processor meshes written to time directories; `vela renumberMesh` gains `-parallel`, `method random`, `method manual` and `writeMaps`. New gate `redistributePar` runs the v1912 tutorial mesh/parallel/cavity step by step against OpenFOAM.
- `cellCentre` sample sets (with `bounds`; `axis` defaults to `xyz` as in OpenFOAM v1912 and v2412).
- `vela snappyHexMesh`: castellation across rotational `cyclic` and
  `cyclicSlip` patch pairs (snapping and layers on them are still refused),
  and the leak path a reachable `locationsOutsideMesh` point writes
  (shortestPathSet tracks, vtk or ensight), both identical to OpenFOAM v1912.
- `vela snappyHexMesh`: snapping (implicit feature snapping) and layers
  across rotational `cyclic` and `cyclicSlip` patch pairs, identical to
  OpenFOAM v1912 on the XiDyMFoam annularCombustorTurbine tutorial (also
  with its blade layers on). Layers on faceZones of type baffle are
  accepted when neither side gets layers. Layers on patches that touch the
  cyclics, and explicit feature snapping across them, are still refused.
- `vela snappyHexMesh` accepts `-decomposeParDict` (unused in a serial
  run, as in OpenFOAM) and `-fileHandler uncollated`, so Allrun lines such
  as turbineSiting's run unchanged.
- `vela snappyHexMesh` adds layers with the `displacementMotionSolver` shrinker (`displacementLaplacian`; uniform, inverseDistance or quadratic diffusivity), solved with OpenFOAM's sequential PCG so the iglooWithFridges tutorial with layers matches OpenFOAM v1912.
- Laplacian mesh-motion diffusivities (`inverseDistance` and friends) accept quoted patch-name regular expressions, as OpenFOAM's patchSet does.
- `vela snappyHexMesh`: refinement regions of `mode distance` (bands of
  levels by distance to a surface or analytic shape), identical to
  OpenFOAM v1912.
- `vela snappyHexMesh`: surface regions named like an existing patch reuse
  that patch, as OpenFOAM does (annularCombustorTurbine's inlet, outlet and
  walls); its faces are re-intersected with the surfaces.
- `vela snappyHexMesh`: `limitRegions` (refinement caps, and cell removal
  with level -1), identical to OpenFOAM v1912.
- `vela snappyHexMesh` accepts background meshes with cells that are not hexahedra (refineMesh's split cells, DTCHull tutorials) while refinement stays away from them, and `distributedTriSurfaceMesh` geometry in serial runs; both tutorials match OpenFOAM v1912 exactly.
- `vela surfaceWrap`: wraps messy CAD surfaces (holes, gaps, overlapping parts, duplicate or inverted triangles, zero-thickness sheets) into one closed, manifold surface around the fluid, from `system/surfaceWrapDict`, with a leak check that writes the path through a hole, regions taken from the input and a quality report (docs/surface-wrapping.md).
- OpenFOAM v2412 cloud functions `particlePostProcessing` (patches), `ReynoldsNumber` and `WeberNumber` (kinematic clouds), written as v2412 writes them; `patchPostProcessing` and `particlePostProcessing` now also run on colliding clouds without a collision model.
- `surfaceFieldValue` reads v2412's `names` and averages over every patch it selects.
- The v2412 `ReynoldsNumber` and `WeberNumber` cloud functions also run on colliding clouds with `pairCollision` (the `icoUncoupledKinematicParcelFoam` hopper tutorials).
- OpenFOAM v2412 one-sided thermal baffles (`compressible::thermalBaffle` with `internal false`: a solid region extruded from an outside wall, its top an ordinary patch), as in v2412's roomWithThickCeiling tutorial.
- OpenFOAM v2412 `step` and `expression` Function1 types; expressions (also `#eval`) now take comparisons, `&&`, `||`, `!` and `?:`, and `arg()`/`time()` in Function1 expressions.

### Changed

- OpenFOAM 13 `incompressibleFluid` cases set an adjustable time step by foamRun's rules (the `maxCo` limit grows by at most `deltaTFactor`, 1.2, a step; no change when nothing limits it).
- OpenFOAM 13 `incompressibleVoF` cases use OpenFOAM 13's own interface compression (as `compressibleVoF` already did) instead of v1912's `cAlpha` compression flux; the two differ where the compressed face value is clipped to [0, 1].
- OpenFOAM 13 rigid-body mesh motion follows OpenFOAM 13's round-off: the quaternion slerp through exp and log, the rotation from the quaternion without normalisation, DBL_EPSILON weight limits, the body distance wave stopped beyond `outerDistance` and the face centre of the swept volumes weighted by projected areas (floatingObject's mesh motion alone went from 1e-9 to 2e-10 of OpenFOAM 13).
- The new faces inside a refined cell start at the point OpenFOAM's hexRef8 starts them (written meshes now list the same face points in the same order).
- Cases whose `system/controlDict` banner names OpenFOAM v2306 or later (such as v2412) follow v2412's rules where they differ from v1912's, including wall-function wall distances measured across touching wall patches (corner cells of v2412's hotRadiationRoom and circuitBoardCooling now match v2412).

### Fixed

- Decomposed adjointOptimisationFoam continued from earlier control points (`controlPointsDefinition fromFile`): the processors no longer race the master rewriting `constant/controlPoints` at start-up (a processor could read a half-written file and stop with "controlPoints: keyword not found"; seen in gate `adjointParallel`).
- Advective and waveTransmissive outlets: the boundary gradient of the field (the explicit viscous stress of the momentum equation) now uses the condition's freshly updated snGrad, as OpenFOAM does, instead of the face values of the last evaluation. pisoFoam runs with an advective outlet were up to 1e-5 off OpenFOAM from the first step; they now match to round-off.
- `vela blockMesh` divides curved edges that a block runs backwards as OpenFOAM v1912 does (inverse grading, reversed), so their points match to the last bit.
- CI: apt downloads time out after 30 s and retry, and installing OpenFOAM in a gate job stops after 15 minutes, so a stuck Ubuntu mirror no longer holds a runner for the whole two-hour job timeout (it did on PR 502's heat-b shard).
- Utilities that read and write a mesh now keep `cyclicSlip` patches as
  `cyclicSlip` in `constant/polyMesh/boundary` (they were written as
  `cyclic`).
- `fluxCorrectedVelocity` in compressible solvers divides the mass flux by the patch density (`rho`), as OpenFOAM does; it used the mass flux as a volumetric flux, which put the outlet velocity off by the density (the angledDuct/angledDuctLTS tutorial outlets). The `rho` entry is accepted.
- CI: the OpenFOAM result cache line in each gate job now counts only that job's replays and runs; a restored cache no longer brings the counts of the run that recorded it.
- OpenFOAM 13 film regions with symmetry planes no longer flow out through them (zero scalar snGrad and constrained `rAU*H()` there); `mappedExtrudedWall` patches count as walls; OpenFOAM 13 parcels limit their substeps as `maxCo/min(max(|s|/l, rootSmall), rootGreat)`.
- OpenFOAM 13 films with `gradSchemes Gauss` (multiRegion/film cylinder and cylinderDripping) no longer use the `filmGauss` gradient, which left curved films up to 0.5% off; film snGrads use OpenFOAM's non-orthogonal delta coefficients.
- Cell-volume intersection (mapFieldsPar `intersection`, mapFields function objects, meshToMesh swaps) could count up to a sixth too much overlap between two cells whose faces coincide within round-off; faces within 1e-10 of the cell size now count as coplanar.
- OpenFOAM 13 cases with motion solvers use OpenFOAM 13's `inverseDistance` diffusivity (no near-wall correction, cell values on boundary faces) and its projected-area face average for `cellMotion` boundary values.
- OpenFOAM 13 foamMultiRun cases of fluid and solid regions ran in v1912's step order (15 % off in U after two steps with kEpsilon), solved G with the wall temperatures from before the coupled update, took the gas walls' kappaEff at the current wall temperature instead of the stored thermo fields, ignored solid relaxation factors named `e` and, with chemistry, left out the first step's pressure time derivative.
- Foundation values in `mol` units were read as kmol (OpenFOAM's unit table counts moles in kmol): a `[(mol/cm^3)^-0.5/s]` rate constant came out 31.6 times too small.
- The `fixedTemperature` fvConstraint's `fraction` was ignored, so the zone was fixed from the start.
- OpenFOAM 13 XiFluid cases: before ignition the unburnt temperature Tu is computed from the unburnt enthalpy after it is set to the enthalpy, as OpenFOAM 13 does (it lagged a step).
- Compressible OpenFOAM Foundation cases with `adjustTimeStep` now set the time step by foamRun's rule (no `maxCo` default, growth at most `deltaTFactor`), as OpenFOAM 13 does.
- `vela polyHexcoreMesh`: a wall lying exactly on a cube face could get the first surface patch instead of its own; domains more than 256 cubes across at the coarsest level are now accepted (the limit applies to the finest level used); `layerControls slidePatches` lets layers slide along box sides.
- `vela polyHexcoreMesh`: skewed wall faces left at the end of meshing (most made by the prism layers, or only skewed in the real coordinates of box cells) are joined to a neighbouring wall face or their cell merged with one or two neighbours; 31 of the 38 meshed v1912 snappyHexMesh tutorials now pass checkMesh (was 23). A domain needing more than 1e8 cubes before refinement is refused instead of running out of memory.
- `vela polyHexcoreMesh` extends thin sheets past their free edges by half a cube (`sheetEdgeExtension`, default 0.5), making up for the rim that the cubes at the edge cannot hold: a test plate keeps 98.5% of its area instead of 87%, and motorBike's Cd drops from 0.427 to 0.422 (snappyHexMesh tutorial mesh 0.414).
- `vela polyHexcoreMesh`: a small cut wall face that is highly skewed (above checkMesh's limit of 4) is joined to the neighbouring wall face of its cell when that lowers the skewness and keeps the cell valid (motorBike: 249 skewed faces to 61, maximum 51 to 12), and cells missing the faces across one axis are dropped as open.
- `vela polyHexcoreMesh`: surfaces lying exactly on cube planes (gap_detection) are moved a billionth of a cube off the lattice, so they are no longer lost.
- `vela polyHexcoreMesh`: prism layers grow on surfaces that run through the domain's sides, as 2-D wings in a slab (aeroFoil and wingMotion: 0% to 93% of the wall faces layered).
- `vela polyHexcoreMesh`: a cell whose wall face stays highly skewed merges with the neighbour cell that moves its centre over the face, when every face of the merged cell keeps a clearly positive pyramid (motorBike: 60 skewed faces to 45).
- `vela polyHexcoreMesh` keeps zero-thickness parts given as a surface and its reversed copy (motorBike's fairing, windshield, mud guards, brake disk): they are cut as walls with fluid on both sides, one patch per side, instead of mostly vanishing. Points close to a sheet snap onto it. motorBike drag with 3 prism layers drops from Cd 0.455 to 0.427 (snappyHexMesh tutorial mesh 0.414).
- `vela polyHexcoreMesh` on the v1912 snappyHexMesh tutorials: cells left with an inverted face pyramid, fewer than four faces or not closed are dropped (their faces become walls of the neighbours), so no tutorial mesh has inverted pyramids any more; a `locationInMesh` inside a cut cube seeds from the nearest uncut cube reached without crossing a surface; surfaces take `file` and region `name` entries, and `layers` takes quoted patch regular expressions, as in snappyHexMeshDict.
- `vela renumberMesh` negates oriented surface fields (OpenFOAM's `phi`) on faces it turns round, and `vela reconstructPar` negates surface values on faces whose processor addressing is negative (renumbered processor meshes), as v1912 does (renumberMesh kept the old sign; reconstructPar wrote such faces out of range).
- Line sample sets (`face`, `midPoint`, `midPointAndFace`) now stop at an `end` point that lies on a face, and a `face` set samples its `start` point when it lies on a face of its cell, as OpenFOAM does.
- Incompressible solvers on a static mesh read the mesh points of the start
  time (`<time>/polyMesh/points`) as OpenFOAM does, instead of the original
  points.
- `vela surfaceWrap`: wrap points that are not neighbours no longer land on the same stretch of a CAD edge, which left overlapping wrap edges there; spikes where the wrap folded back sharper than 60 degrees are smoothed out, and thin strips of triangles along feature edges collapse, so meshers get no needle cells there.
- `thermoCoupleProbes` with the `RKCK45` or `rodas23` ODE solver now takes OpenFOAM's adaptive steps, so bead temperatures match OpenFOAM at the solver's own tolerance (the thermocoupleTestCase tutorial's rodas23 differed by up to 5e-5 before).

### Performance

- The exact geometric predicates of Vela's Delaunay triangulations (foamyHexMesh, foamyQuadMesh, delaunayMesh) keep short expansions off the heap and sum expansions in one pass: degenerate inputs (points on common spheres) are resolved several times faster, with the same results.
- On moving meshes, GAMG reuses a coarse level whole when its finer structure and aggregates come out the same as at the last agglomeration, and no longer copies the matrix coefficients to the host when the agglomeration weights are face areas. Results are unchanged.
- `vela polyHexcoreMesh`: about half the memory on large meshes (LES motorBike, 3.6M cells: 11.2 GB to 5.3 GB peak, 343 s to 298 s): uncut cubes keep no face polygons while the cut cells are built, and agglomeration works in place on the faces of cut cells only. snappyHexMesh (serial) takes 1372 s and 4.6 GB for 3.2M cells on the same case.
- `vela polyHexcoreMesh` is about 30% faster on large meshes (LES motorBike, 3.6M cells: 298 s to 206 s; motorBike 41 s to 29 s) with the same meshes: prism-layer checks only look at the cells the layers change, faces of plain cubes are built once, and the skew passes reuse geometry instead of recomputing the whole mesh.
- `vela snappyHexMesh` no longer rescans every triangle edge of a surface on each inside/outside test (distributedTriSurfaceMesh tutorial: from over 15 minutes to under 4).

## [0.7.0] - 2026-12-22

### Highlights

- **Coverage:** `vela` now runs 102 of OpenFOAM v1912's 103 solver applications (78 in 0.6.0) and 154 of its 158 utilities (79), each checked against v1912 on its tutorials; see [docs/features.md](docs/features.md).
- **Newer OpenFOAM:** cases from OpenFOAM v2412 and the Foundation's v11 to v13 run: `foamRun` and `foamMultiRun` modules (fluid, multicomponentFluid, compressibleVoF, XiFluid, films, shockFluid), fvModels and fvConstraints, v2412 compressibleInterIsoFoam, acousticFoam, file handlers and the v2412 adjoint shape and topology optimisation.
- **Solvers:** chtMultiRegionTwoPhaseEulerFoam, compressibleInterFilmFoam, coalChemistryFoam, engineFoam, the remaining Lagrangian solvers (simpleSprayFoam, kinematic and reacting parcel variants, MPPICInterFoam, moving-mesh variants), solidFoam, interface tracking and the finite-area solvers.
- **Multiphase and Euler:** local time stepping, Crank-Nicolson, population balances, phase change with velocity groups, wall boiling regimes and the remaining interfacial models in the Euler-Euler solvers; isoAdvector on moving meshes and in parallel.
- **Optimisation:** adjointOptimisationFoam shape optimisation with B-spline and Bezier parameterisations, quasi-Newton, SQP and constraint-projection updates, multi-point runs and averaged primal fields.
- **Meshing and utilities:** snappyHexMesh with layers, zones, gap refinement and cyclics; the triSurface and surfMesh tools, mesh manipulation (stitchMesh, splitMesh, mirrorMesh, refineMesh, collapseEdges, ...), redistributePar, post-processing and format converters, all writing what v1912 writes.
- **Parallel and moving meshes:** decomposed runs of the multiphase, Lagrangian, film and finite-area families; overset in parallel; rigid-body and 6-DoF motion, layer addition and removal, CrankNicolson on moving meshes.
- **Speed:** warp-per-cell GPU chemistry with stiff cells on the CPU, ISAT/TDAC, mesh geometry on the device, faster particle clouds and adaptive refinement, GAMG-preconditioned PCG for large systems.
- **CI:** the OpenFOAM result cache now hits on pull requests, and every gate job is part of the required check.

### Added

- `acousticFoam` (OpenFOAM v2412): the acoustic pressure wave equation `d2dt2(pa) = c0^2 laplacian(pa)`, and the `acousticWaveTransmissive` boundary condition. Matches v2412 to 1e-15; the vibrationShell coupling of the obliqueAirJet tutorial is not supported.
- `activeBaffleVelocity` and `activePressureForceBaffleVelocity` (baffles that open by rescaling a wall and a cyclic pair on the same faces) in pimpleFoam and simpleFoam; the pressure-force one was PDRFoam-only. Validated against OpenFOAM v1912 on a PDRMesh-made baffled channel (gate `activeBaffle`, about 1e-14, open fractions exact, a restart and force/pressure thresholds).
- adjointOptimisationFoam: averaged primal fields (`averaging { average true; startIter N; }`, written as `<name>Mean`, mean objective file) in single runs and in the shape-optimisation loop, and the ATC `maskType pointCells` and `nSmooth` limiter options, as OpenFOAM v1912 runs them (the motorBike sensitivity-map and shape-optimisation tutorials).
- adjointOptimisationFoam: the `Bezier` and `BezierFI` sensitivity types (Bezier parameterisation from `optimisationDict/Bezier` and the `dxidXj_<i>` point fields; `BezierFI` with its dx/db Laplace solves), written to `optimisation/<type>Derivatives` as OpenFOAM v1912 writes them.
- adjointOptimisationFoam: the face-based `surface` sensitivity type (`faceSensNormal<solver>(E)SI`), so the naca0012 moment shape-optimisation tutorial runs.
- `adjointOptimisationFoam` runs multi-point cases: several primal solvers (one per operating point) with `useSolverNameForFields`, one adjoint manager each with its `operatingPointWeight`, an adjoint Spalart-Allmaras model per adjoint solver, and shape optimisation on the weighted sensitivities. Both v1912 multiPoint sbend tutorials match (gate `adjointMultiPoint`).
- `vela writeMorpherCPs`, `vela writeActiveDesignVariables` and `vela computeSensitivities`: the adjoint optimisation utilities of OpenFOAM v1912 (volumetric B-splines morphing boxes), validated against v1912 by `tests/adjoint/adjoint_utilities_validation.sh`.
- adjointOptimisationFoam runs OpenFOAM v2412 shape optimisation (`designVariables` of type `shape`): volumetric B-spline boxes with steepestDescent, conjugateGradient, BFGS, DBFGS, SR1, SQP and constraintProjection, v2412 null adjoint solvers, `transformBox` control points, the objectives `uniformityCellZone`, `uniformityPatch`, `flowRate`, `flowRatePartition`, `nutSqr` and `powerDissipation`, objective normalisation, continuation restarts, Bezier E-SI/SI/FI derivatives, and every v2412 output file of the loop. New gate `adjointShapeV2412` against stored v2412 results.
- adjointOptimisationFoam runs OpenFOAM v2412 porosity-based topology optimisation (`designVariables` of type `topO`, `updateMethod nullSpace`, the `topOSource` fvOption): Helmholtz filtering, all seven v2412 interpolation functions, given or Darcy-based `betaMax`, fixed and adjoint porous zones, objective `target`s, the `adjointOutletVelocityFlux` outlet, and v2412's output files including the fluid-solid interface surfaces (`optimisation/topOIsoSurfaces`). New gate `adjointTopologyV2412` against stored v2412 results.
- adjointOptimisationFoam runs OpenFOAM v2412 sensitivity-map cases (`optimisation/designVariables` layout): v2412's mesh-movement adjoint source, E-SI `surfacePoints` sensitivities, adjoint eikonal flow term and wall distance, multi-point solver-named fields, and v2412's objective and `uniform/` files. Nine v2412 sensitivityMaps tutorials agree with v2412; new gate `adjointV2412` against stored v2412 results.
- Adaptive refinement (dynamicRefineFvMesh) can start from a mesh that has `cellLevel` and `pointLevel` but no `refinementHistory`, such as the snappyHexMesh mesh of the interFoam RAS motorBike tutorial, matching OpenFOAM v1912.
- OpenFOAM gate `annularThermalMixer`: the rhoPimpleFoam tutorial (rotating cellZone behind cyclicAMI baffles) on a 35k-cell version of its snappyHexMesh mesh, 10 adjustable steps.
- `vela attachMesh` re-attaches a detached interface from `polyMesh/meshModifiers` (attachDetach), matching OpenFOAM v1912's attachMesh.
- reactingMultiphaseEulerFoam: the three-phase `AttouFerschneider` drag model (gas-liquid, gas-solid and liquid-solid forms; also with `faceMomentum`), validated against OpenFOAM v1912 on a three-phase bubble column (~1e-8).
- `vela autoPatch`: split the boundary into patches at feature edges, matching OpenFOAM v1912 (patch names, face order, written mesh).
- `surfaces` writes `surfaceFormat boundaryData` (the `timeVaryingMappedFixedValue` input) and samples turbulenceFields' symmetric tensors (`R`, `devReff`), with v1912's evaluated values on coupled patches; the surfaceMountedCube initChannel profile matches v1912 to about 1e-12.
- `ensightWrite` takes `consecutive` and `overwrite` as v1912's ensightCase.
- `sixDoFRigidBodyMotion` accepts the default `updateControl timeStep; updateInterval 1;` (wingMotion2D_pimpleFoam runs under `-strict`).
- `surfaces` writes `surfaceFormat ensight` (collated or not, ascii or binary) as v1912's ensightSurfaceWriter, and sampled-plane polygons now start at the vertex v1912's cut walk starts them.
- `cuttingPlane` surfaces (and `surfaceFieldValue` sampled cuttingPlanes) are regularised as v1912 by default (its isoSurface point algorithm: snapped cell centres and points, merged corners, `mergeTol`), and `isoSurface` surfaces are new; both match v1912 point for point.
- buoyantPimpleFoam accepts `CrankNicolson` time derivatives, validated against OpenFOAM v1912 (hotRoomCompressibleCN).
- Reaction rates: SRI fall-off, chemically-activated (Lindemann, Troe, SRI),
  LandauTeller, Janev, powerSeries and nonEquilibriumReversible reactions,
  matching OpenFOAM v1912 (whose chemically-activated rates read k0 and kInf
  from the same entries).
- Viscosity models `Arrhenius<Newtonian|BirdCarreau|Casson|CrossPowerLaw|HerschelBulkley>`
  scaled by `exp(-alpha (T - Talpha))`; the `energyTransport` function object
  accepts dimensioned coefficients, its `viscousDissipation` fvOption and
  equation relaxation, and registers its temperature for them.
- Thermophysical models: `Boussinesq`, `adiabaticPerfectFluid` and
  `PengRobinsonGas` equations of state and `WLF` transport, in the
  combinations OpenFOAM v1912 builds.
- Combustion models: `diffusion`, `FSD` and `zoneCombustion` in fireFoam,
  `diffusionMulticomponent` in reactingFoam and its relatives.
- `VELA_PROFILE=2`/`3` now prints the per-kernel timing table for chtMultiRegionFoam runs too (all regions together).
- `chtMultiRegionTwoPhaseEulerFoam`: solid regions coupled to reacting two-phase Euler fluid regions through `compressible::turbulentTemperatureTwoPhaseRadCoupledMixed`, validated against OpenFOAM v1912 on the solidQuenching2D tutorial (`tests/cht/two_phase_euler_validation.sh`).
- Wall boiling: the transition and film boiling regimes of `alphatWallBoilingWallFunction` (`Spiegler`, `Zuber`, `HuaXu`, `Jeschar`, `Schroeder`, `Bromley`).
- Two-phase Euler: `mixtureKEpsilon` next to symmetry patches.
- Lagrangian clouds write the fields of the `voidFraction` (`<cloud>Theta`), `particleErosion` (`<cloud>Q`) and `patchCollisionDensity` (`<cloud>:collisionDensity`, `<cloud>:collisionDensityRate`) cloud functions as OpenFOAM v1912, restarts included.
- coalChemistryFoam (`vela` with `application coalChemistryFoam`): a
  transonic compressible reacting carrier with a coal cloud
  (`constantRateDevolatilisation`, `COxidationKineticDiffusionLimitedRate`
  char burnout, parcel radiation) and a thermo-only limestone cloud
  (`basicThermoCloud`), validated against OpenFOAM v1912 on the
  simplifiedSiwek tutorial (`tests/lagrangian/coal_validation.sh`).
- Cloud radiation in P1: `binaryAbsorptionEmission` with
  `cloudAbsorptionEmission`, `scatterModel cloudScatter`, and the clouds'
  `radAreaP`, `radT4` and `radAreaPT4` fields.
- The legacy transonic pressure equation for compressible reacting solvers
  with clouds (`transonic yes`).
- simpleCoalParcelFoam (`vela` with `application simpleCoalParcelFoam`):
  a steady compressible reacting carrier with a steady coal cloud,
  validated against OpenFOAM v1912 on a channel with the simplifiedSiwek
  coal physics (`tests/lagrangian/simple_coal_validation.sh`).
- Clouds scale (transient) and relax (steady) their radiation sums with
  the `radiation` source term coefficient, and read them back on restart.
- coalChemistryFoam runs decomposed (`-parallel`), matching OpenFOAM v1912's own decomposed run (gate case `coalSiwek`).
- Coded function objects: `mesh().cellZones()` (`cellZoneMesh`, `cellZone`), `UIndirectList`, new fields with a patch type (`zeroGradientFvPatchField<T>::typeName`) and `store()`, which hands the field to the run for later calls and for the function objects after it. The rhoPorousSimpleFoam angledDuct/implicit tutorial now runs unchanged and its `cellZoneID` cutting plane matches v1912.
- `codedFixedValue` point conditions for the Laplacian mesh-motion solvers (the XiDyMFoam oscillatingCylinder tutorial now runs; its mesh motion matches v1912).
- `vela collapseEdges` collapses short and in-line edges (system/collapseDict, without face collapsing), matching OpenFOAM v1912's collapseEdges, including the biconic25-55Run35 tutorial.
- `vela combinePatchFaces` merges coplanar faces of a cell on the same patch and removes in-line boundary points, matching OpenFOAM v1912's combinePatchFaces, including on the flange snappyHexMesh tutorial.
- `compressibleInterFilmFoam`: compressibleInterFoam with a thermoSingleLayer surface film and the `VoFPatchTransfer` film/VOF transfer model, matching OpenFOAM v1912 (gate `interFilm`).
- `compressibleInterIsoFoam` (OpenFOAM v2412): compressibleInterFoam with isoAdvector phase-fraction advection (reconstructionScheme `isoAlpha` or `gradAlpha`), with v2412's compressibility sources in the advection, its conservative bounding, the face velocity `Uf` in the ddt correction (written for restarts), the mixture viscosity and interface curvature kept from the previous temperature equation, and no `contErr/rho*p` term in the temperature equation. Matches v2412 to about 1e-10 on the depthCharge2D/3D and climbingRod tutorials.
- Dictionaries accept the inline expression form `${{ expr }}` (OpenFOAM v2012+), evaluated as `#eval`.
- Coupled vector solves (`type coupled; solver PBiCCCG;` with vector tolerances, as in the pisoFoam cavityCoupledU tutorial), including v1912's single diagonal for all components; validated against OpenFOAM v1912 to round-off (gate `coupledSolver`).
- Engine solvers with crank-angle time (crankConRod): `coded` and `momentum` function objects run, with OpenFOAM's user-time conversions (timeStart/timeEnd, runTime intervals, coded `timeToUserTime`/`userTimeToTime`/`setDeltaT`), so the kivaTest tutorial runs with its own function objects.
- `CrankNicolson` time schemes on moving meshes in `pimpleFoam`, `interFoam`
  and `interIsoFoam` (including the `floatingObject` tutorial's own
  `CrankNicolson 0.5`), matching OpenFOAM v1912: off-centred mesh flux for
  relative fluxes and `movingWallVelocity`, old-time volumes, and the
  mesh-face-velocity `ddtCorr` history. Other solvers still refuse it.
- `CrankNicolson` now works in buoyantPimpleFoam and in interFoam on moving meshes, as in OpenFOAM v1912. On a moving mesh this covers the volume-weighted history, the face-velocity flux correction, and the off-centred mesh flux used by `movingWallVelocity` and `makeRelative`. Restarts read and write v1912's `V0`, `Uf_0`, `meshPhiCN_0`, `ddtCorrDdt0(Uf)` and `ddt0(p_rgh)` files. The floatingObject tutorial with `CrankNicolson 0.5` matches v1912 to about 5e-9. The `restart` gate adds hotRoom buoyantPimpleFoam and damBreak on a stretching mesh, and now also compares both codes' uninterrupted runs.
- `vela createBaffles` selects faces with a `triSurfaceMesh` surface (as circuitBoardCooling does) and honours `flip`.
- `vela createBoxTurb`: isotropic turbulence boxes (U, k, div(U)) and the cyclic box mesh, identical to v1912 serial and with `-parallel`.
- Cylindrical coordinate systems in function objects: `momentum` with `cylindrical true` (angular momentum columns and `writePosition` fields), `fieldCoordinateSystemTransform` with a cylindrical system, and `timeInfo` `perTimeStep`; validated against OpenFOAM v1912 on the pipeCyclic tutorial (gate `cylindricalFO`).
- `vela decomposePar` writes `sixDoFRigidBodyDisplacement` point patches (with `libs (sixDoFRigidBodyMotion)`) as v1912 does: motion state, body, restraints, constraints, solver, and `initialPoints`/`value` mapped per processor point.
- `vela deformedGeom <factor>` moves the mesh points by a factor times the point-interpolated velocity of each time, matching OpenFOAM v1912's deformedGeom file for file.
- `DEShybrid` convection scheme (OpenFOAM v1912) for incompressible solvers with a turbulence model, and `maxDeltaxyzCubeRoot` as the `hmax` delta of `IDDESDelta`; the v1912 LES tutorials periodicHill (steadyState, transient) and surfaceMountedCube fullCase are gated against OpenFOAM.
- The DES and DDES models (Spalart-Allmaras and k-omega SST) accept `delta vanDriest`, recomputed from the wall y* before each turbulence correction as in OpenFOAM v1912; the `pimpleFoam/LES/vortexShed` tutorial now runs.
- `surfaces` function object: `type distanceSurface` (the iso-surface at a distance from a triangulated surface), cut as OpenFOAM v1912's isoSurfaceCell with its regularisation, so the simpleFoam and rhoSimpleFoam squareBend sampling (and its `functionObjectSurface` uniformity) now runs; faces, their order and coordinates match v1912.
- Validation: the simpleFoam and rhoSimpleFoam squareBend sampling function objects, including the distanceSurface plane and its uniformity, are now compared with OpenFOAM v1912 in the function object gate.
- The `div` function object also takes a vector field (for example `lambVector`, as in the channel395DFSEM tutorial), with its `div(<field>)` Gauss linear scheme; validated against OpenFOAM v1912 in the function-object gate, with fieldAverage of the result.
- The `translatingWallVelocity` boundary condition, and meshes whose internal
  faces list a cell's neighbours out of order (accepted by OpenFOAM; the
  driftFluxFoam tank3D tutorial), validated against OpenFOAM v1912.
- dsmcFoam now runs on meshes with `cyclic` patches: molecules cross to the matching face of the neighbour patch, as in OpenFOAM v1912, and a rotational cyclic turns their velocity. The freeSpacePeriodic tutorial (with a restart) and a rotational-sector case match v1912 exactly, and both are now part of the `dsmc` gate.
- reactingFoam family: EDC (v1981 to v2005) with `chemistry off` computes and writes `kappa` with no reaction, as v1912 (SandiaD_LTS's own setting); PaSR and EDC with `active false` write their zero `kappa` (chokedNozzle). Gate case SandiaD in the reacting gate.
- Validation gates: pimpleFoam `ellipsekkLOmega` (kkLOmega on the mirrored tutorial mesh, 3 steps), `decayIsoTurb` (kEqn LES from createBoxTurb on 32^3, 5 steps, energySpectrum compared), the createZeroDirectory `motorBike` simpleFoam run and the first chtMultiRegionFoam step of `snappyMultiRegionHeater` (snappy + splitMeshRegions mesh, v1912 aliasing emulated) match OpenFOAM v1912 to ~1e-7 or better.
- chtMultiRegionSimpleFoam/chtMultiRegionFoam: the `energyCoupling` loops of `SIMPLE`/`PIMPLE` (OpenFOAM's loopControl: energy-only passes with frozen flow, `timeStart`/`timeEnd`, convergence on each field's first residual of the step, `onLoop`/`onConverged`/`onEnd` firing `externalCoupled`), so the externalCoupledHeater tutorial runs as written.
- `energyJumpAMI`: `fixedJumpAMI` and `uniformJumpAMI` on the temperature of compressible solvers (the energy's jump as v1912's `energyJumpAMI`). Cases `ejAMIEnthalpy` and `ejAMIUniform` in gate `energyJump`.
- Jump cyclics (`fixedJump`, `uniformJump`, `fan`) on the temperature of compressible solvers: the energy takes v1912's `energyJump`, whose jump is the energy at the temperature jump, he(p, jump), with the face cells' composition (for hConst an offset by Tstd, as in v1912). Gate `energyJump` (`tests/solvers/energy_jump_validation.sh`).
- `engineFoam` (OpenFOAM v1912's spray engine solver): sprayFoam on a layered
  engine mesh with a crank-angle time. Injection times (SOI, duration and
  Function1 table times) are read in crank-angle degrees, as OpenFOAM does.
  The solver also writes the engine summary (`logSummary.<start>.dat`).
  Validated against OpenFOAM on the kivaTest engine with aachenBomb's spray,
  including a restart.
- `vela ensemble`: runs many cases at once in one process, so that small cases (parameter sweeps) share one GPU. Each case runs on its own host thread and CUDA stream with its own memory pools, graph caches and notices, writes its own log, and gives exactly the bytes of a single run. Gate `tests/ensemble/ensemble_validation.sh`; see docs/ensemble.md.
- `ensightWrite` `nodeValues true` (point data, serial runs), identical to OpenFOAM v1912's output in ascii and binary; used by the simpleFoam windAroundBuildings tutorial.
- `epsilonWallFunction` supports `lowReCorrection` (below yPlusLam: epsilon = 2 k nu/y^2 and no production), as in OpenFOAM v1912, so the simpleFoam bump2D tutorial is no longer refused. Gated against v1912 on pitzDaily k-epsilon.
- cyclicAMI and cyclicPeriodicAMI patches in twoPhaseEulerFoam, multiphaseEulerFoam and the reacting
  Euler solvers (no ddt flux correction on AMI faces, as OpenFOAM v1912).
- Cyclic patches and decomposed (`mpirun ... vela -parallel`) runs in all Euler-Euler solvers (twoPhaseEulerFoam, reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam and multiphaseEulerFoam cases, including `faceMomentum` and per-phase turbulence); validated against OpenFOAM v1912 on bubble columns with cyclic side walls and against OpenFOAM's own decomposed runs. The kinetic-theory `Schaeffer` friction works across cyclic and processor patches too (decomposed LBend). Other coupled patches (cyclicAMI, ...) are still refused.
- reactingTwoPhaseEulerFoam / reactingMultiphaseEulerFoam: the `EDC` combustion model (v1981, v1996, v2005, v2016) in reacting phases, with the phase's turbulence k and epsilon.
- Euler solvers (twoPhaseEulerFoam, reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases): the rest of v1912's drag models (GidaspowSchillerNaumann, Gibilaro, IshiiZuber, Lain, SyamlalOBrien, TomiyamaAnalytic, TomiyamaCorrelated; reacting solvers also TomiyamaKataokaZunSakaguchi, Beetstra and Tenneti), the Tomiyama swarm correction, the VakhrushevEfremov, Tomiyama and Wellek aspect ratio models, Lamb virtual mass, spherical and constantNu heat transfer and hyperbolic blending, matching OpenFOAM v1912 to ~1e-8 on new bubble-column gates.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases: the isothermal phase models (`pureIsothermalPhaseModel`, `multiComponentIsothermalPhaseModel`), which solve no energy equation and keep their temperature.
- twoPhaseEulerFoam and reactingTwoPhaseEulerFoam kineticTheory: the remaining v1912 submodels (HrenyaSinclair viscosity and conductivity, `none` viscosity, LunSavage radial distribution, JohnsonJacksonSchaeffer friction) and `equilibrium on`, validated against OpenFOAM v1912.
- `kOmegaSSTSato` phase turbulence (Sato bubble-induced viscosity in the liquid) in twoPhaseEulerFoam and reactingTwoPhaseEulerFoam cases, validated against OpenFOAM v1912.
- The Euler-Euler solvers accept the `limitTemperature` fvOption with its `phase` entry (the phase's energy clipped after its solve), and apply fvOptions constraints to the phase energy equations; gates in all three Euler scripts.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases: the `linearTsub` diameter model (bubble diameter from the liquid subcooling), validated against OpenFOAM v1912.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases accept local time stepping (`localEuler`, PIMPLE `maxCo`, `maxDeltaT`, `rDeltaTSmoothingCoeff`), with `faceMomentum` in the two-phase solver, population balances, IATE, species and phase change, granular phases, mixtureKEpsilon and reacting phases (`maxIntegrationTime`); nine new validation gates.
- Local time stepping in the reacting Euler solvers on meshes with cyclic patches and in decomposed runs (processor and processorCyclic patches): the rDeltaT smoothing wave crosses coupled faces in OpenFOAM's order.
- reactingMultiphaseEulerFoam cases: `PIMPLE { partialElimination yes; }` (implicit drag coupling of the phase velocities and fluxes after the pressure corrector), pU and faceMomentum.
- Reacting Euler solvers: `thermalPhaseChangePopulationBalanceTwoPhaseSystem` and `...MultiphaseSystem` (thermal phase change with a population balance of one velocity group), with the `phaseChange` drift and `wallBoiling` nucleation models, validated against OpenFOAM v1912.
- Thermal phase change with a population balance of several velocity groups (`thermalPhaseChangePopulationBalanceMultiphaseSystem`), and faceMomentum with several velocity groups, in reactingMultiphaseEulerFoam cases.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases: `phaseTransfer` with the `deposition` model (blended droplet deposition onto a surface phase, in the pressure, momentum and energy equations; pU and faceMomentum).
- Thermal phase change in the reacting Euler solvers: the `polynomial` saturation model (Tsat as a polynomial in p), validated against OpenFOAM v1912.
- `Raoult` and `nonRandomTwoLiquid` interface compositions in the reacting Euler solvers (interfaceCompositionPhaseChange systems), validated against OpenFOAM v1912.
- reactingMultiphaseEulerFoam cases: stationary phases with PIMPLE `faceMomentum yes` (also with partialElimination), validated against OpenFOAM v1912.
- reactingMultiphaseEulerFoam cases: stationary phases (`pureStationaryIsothermalPhaseModel`), such as a fixed porous bed: no momentum or energy equation, moving phases limited by the void fraction, validated against OpenFOAM v1912.
- twoPhaseEulerFoam, reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases accept PIMPLE `transonic yes` (the phase compressibility parts with `div(phid, p_rgh)`), with and without `faceMomentum`; six new validation gates.
- twoPhaseEulerFoam cases accept sensible-enthalpy phases (`energy sensibleEnthalpy`), with OpenFOAM v1912's shared `dpdt` field (validated on a bubble column with both phases on enthalpy).
- twoPhaseEulerFoam cases accept `faceMomentum yes` (OpenFOAM v1912's face-momentum pressure corrector), with drag, virtual mass, lift, wall lubrication, turbulent dispersion, phase pressure, kinetic theory and MRF; six new validation gates.
- Wall boiling in the reacting Euler solvers: the KocamustafaogullariIshii departure diameter of `alphatWallBoilingWallFunction`, validated against OpenFOAM v1912.
- The `externalCoupled` function object now works in decomposed multi-region runs (chtMultiRegionFoam's `externalCoupledHeater` tutorial on 4 processors). As in OpenFOAM v1912, the master writes each patch's rows processor by processor and merges shared points in the patch geometry. Each processor reads its own rows from `<field>.in`.
- `externalCoupledTemperature` and `externalCoupled` boundary conditions, and the `externalCoupled` function object in single-region solvers (rhoPimpleFoam and the other solvers that run function objects), as OpenFOAM's `externalCoupledSquareBendLiq` tutorial uses them: the wall temperature, heat flux and heat transfer coefficient are reported to the external program and the condition's coefficients are read back. Gate `externalCoupledSingleRegion` (`tests/solvers/external_coupled_validation.sh`).
- `vela extrude2DMesh` extrudes a 2-D polyMesh or a polygon surface into layers of cells (linearDirection, sector, wedge), matching OpenFOAM v1912's extrude2DMesh.
- `vela extrudeMesh` adds layers to the source mesh itself (`constructFrom mesh`, as in the waterChannel tutorial), writing the `addedCells` cell set like OpenFOAM v1912.
- `vela extrudeMesh` extrudes surfaces (`constructFrom surface`; VTK, OBJ and STL files) into layered meshes as OpenFOAM v1912 does, so the overset cylinder tutorials build their meshes with Vela.
- OpenFOAM's file handlers in decomposed runs: `-fileHandler collated` (`processors<n>/` with decomposedBlockData files), `masterUncollated`, `-ioRanks` groups (`processors<n>_<a>-<b>/`) and `-roots` (processor directories under other roots), also through `FOAM_FILEHANDLER`/`FOAM_IORANKS`. `vela decomposePar` writes and `vela reconstructPar` reads the collated form (decomposePar `-copyUniform`), and `vela foamFormatConvert -parallel` turns collated data into `processor<N>/` directories. New gate `fileHandler` runs the v1912 IO/fileHandler tutorial step by step against OpenFOAM.
- `vela decomposePar` and `vela reconstructPar` split and join Lagrangian clouds (coordinates mapped as v1912 does, positions recomputed on the whole mesh, every parcel field and the collision records) and DimensionedFields (`::Internal`, e.g. `kinematicCloud:UTrans`).
- Clouds are written in binary under `writeFormat binary`, as OpenFOAM writes them, and binary clouds are read back on restarts.
- Surface-film inlet conditions `inclinedFilmNusseltHeight`, `inclinedFilmNusseltInletVelocity` and
  `filmHeightInletVelocity`, validated against OpenFOAM v1912 on the rivuletPanel film with a
  Nusselt inlet (gate `filmInlet`).
- fireFoam surface film on a pyrolysing panel: the thermo film with the
  gas solved, its evaporation in the gas equations and Courant number,
  `filmPyrolysisRadiativeCoupledMixed` on the gas and panel sides, and the
  film's `Tf` `mappedField` (panel `T`) and `inletOutlet`. Validated
  against v1912 on flameSpreadWaterSuppressionPanel (about 1e-11).
- `fieldExtents` and `fieldMinMax` function objects with `region <film region>` in reactingParcelFoam: they read the surface film's mesh and fields and write to `postProcessing/<region>/<name>`, as OpenFOAM v1912 (the rivuletPanel tutorial, now gated against v1912 in the film cloud gate).
- reactingParcelFoam runs the filter tutorial: `<kind>LookupTableInjection` injection models, the `facePostProcessing` cloud function (.dat totals and .vtp surfaces) and the patch interaction `writeToFile` table, as OpenFOAM v1912.
- Decomposed finite-area runs: `mpirun -np N vela -parallel` runs surfactantFoam, sphereSurfactantFoam and liquidFilmFoam on `decomposePar`'s processor area meshes, with v1912's processor-patch weights, point normals and (lagged) vector coupling. Gated against v1912's decomposed runs on 2 and 8 processors.
- finiteArea solvers: the `areaWrite` function object (ensight and vtk surfaces of the area fields, laid out as OpenFOAM v1912 writes them, including restarts). `vela checkFaMesh` now also handles 2-D area meshes with empty patches.
- Finite-area layer (OpenFOAM v1912's `finiteArea` library): area meshes from `constant/faMesh`, area and edge fields, the `fam`/`fac` operators, `faSchemes` and `faSolution`. New: `vela makeFaMesh` and `vela checkFaMesh` (byte-identical to v1912 on the finiteArea tutorials) and the solvers surfactantFoam, sphereSurfactantFoam and liquidFilmFoam (matched to v1912 to round-off; gate `tests/finiteArea/finite_area_validation.sh`).
- Boundary condition `fixedFluxExtrapolatedPressure`: a `fixedFluxPressure`
  whose patches keep `HbyA`'s extrapolated values in `constrainHbyA`, as in
  OpenFOAM v1912, in every solver that constrains `HbyA`.
- `fixedPressureCompressibleDensity` boundary condition (cavitatingFoam's density: rholSat + psil (p - pSat) from the patch pressure at every update), validated against OpenFOAM v1912 on the throttle tutorial (case `throttleRhoBC` of the cavitatingFoam gate).
- `vela flattenMesh`: flattens the front and back planes of a 2-D mesh, matching OpenFOAM v1912.
- The `flowRateOutletVelocity` boundary condition (`volumetricFlowRate`), and `surfaceFieldValue` of `rhoPhi` in the VOF solvers, so the interIsoFoam iobasin tutorial runs. Validated against OpenFOAM v1912.
- `vtkWrite` and `ensightWrite` accept regular expressions in `fields`, and `wallBoundedStreamLine` reads a `patchSeedCoeffs` sub-dictionary and seeds the random subset of faces that OpenFOAM v1912 picks when a patch has more faces than `maxPoints`; the motorBike and movingCone tutorials now run. Validated against v1912 in the function-object gate.
- `vela foamDataToFluent` writes fields as Fluent data files, matching OpenFOAM v1912's foamDataToFluent log and files.
- `vela foamFormatConvert` rewrites mesh and field files in the `system/controlDict` write format (ASCII, binary, compressed, precision), byte-identical to OpenFOAM v1912 apart from the banner.
- `vela foamRestoreFields`: OpenFOAM's foamRestoreFields utility (`-method mean|orig`, `-dry-run`, `-verbose`, named fields, `-processor`, `-withZero`, `-constant`), renaming in OpenFOAM's order with an identical log.
- `vela foamToEnsightParts` writes an EnSight Gold case with one part per cellZone and patch, matching OpenFOAM v1912's foamToEnsightParts log, partsInfo and output byte for byte.
- `vela foamToEnsight` writes a case in EnSight Gold format (binary or ascii, field/patch selection, regions, polyhedra), matching OpenFOAM v1912's foamToEnsight log and output byte for byte.
- `vela foamToGMV` writes GMV input files, matching OpenFOAM v1912's foamToGMV log and plotGMV files byte for byte.
- forces and forceCoeffs: `porosity` (forces of the porosity models), force bins (`binData`) and `writeFields`; runTimeControl: the `average` condition, `satisfiedAction setTrigger` and `controlMode` trigger for function objects. The simpleFoam simpleCar tutorial now runs; validated against OpenFOAM v1912 (gate `porosityForces`).
- OpenFOAM 13 `compressibleVoF` cases on moving meshes: OpenFOAM 13's mesh-motion forms and its compressible `correctPhi` (sloshingTank2D matches OpenFOAM 13); turbulent heat transport as `rho Cp nut` per phase without `alphat`; the `prghEntrainmentPressure` boundary condition; `rotatingMotion` with a `scale` omega; `volFieldValue` with OpenFOAM 13's `cellZone` selection. The ballValve tutorial now runs (its non-conformal couples are still approximated).
- OpenFOAM 13 `compressibleVoF` cases (`phaseProperties`,
  `physicalProperties.<phase>`, `pRef`) run with OpenFOAM 13's numerics:
  MULES controls and limiter, `interfaceCompression`, the OpenFOAM 13
  temperature equation and viscous stress, fvConstraints `bound`, liquid
  (`properties liquid`) thermophysics with `liquidProperties` surface
  tension, fvModels `compressible::VoFCavitation` (Kunz, Merkle,
  Schnerr-Sauer), and the OpenFOAM 13 adjustable time step. Matches OpenFOAM 13 to
  1e-9 or better (gate `foundationCompressibleVoF`).
- OpenFOAM 13 film regions next to an air (`fluid`) region in `foamMultiRun` cases (multiRegion/film/rivuletBox): `mappedFilmSurface`/`mappedExtrudedWall` coupling with `filmSurfaceVelocity`, `mappedValue`, `mappedFilmPressure` and `coupledTemperature`, OpenFOAM 13's buoyant transient `fluid` pressure-corrector forms, and the `fluid` module's `hydrostaticInitialisation` (`ph_rgh`); validated against OpenFOAM 13 (gate `foundationFilmBox`).
- OpenFOAM 13 `film` module: the film energy equation (`solver film;`) and `film` regions coupled to `solid` regions in `foamMultiRun` cases (`mappedFilmWall`, `coupledTemperature`, OpenFOAM 13 stage order and time-step control); validated against OpenFOAM 13 to 2e-13 (gate `foundationFilmPanel`).
- OpenFOAM Foundation `multicomponentFluid` cases run as rhoReactingFoam or rhoReactingBuoyantFoam when
  they use heRhoThermo; `multicomponentMixture` with `defaultSpecie`, `const`/`eConst`/`Boussinesq` with
  internal energy, and steady `fluid` cases with `div(phi,K)` and `div(phi,(p|rho))` are read.
- `Gauss multivariateIndependent { ... }` for `div(phi,Yi_h)` (each specie with its own scheme), as v1912.
- OpenFOAM Foundation radiation settings: short absorption/scatter model names (`constant` with
  `constantCoeffs`, ...) and the wall emissivity given in the `G`/`IDefault` conditions
  (`emissivityMode lookup`); a `libs` list in `system/functions`.
- fvOptions `selectionMode geometric` (OpenFOAM v2012+): topoSet sources with
  `use`/`add`/`subtract`/`subset`/`invert` actions, including sources moved by
  a `solidBodyMotionFunction` (re-selected every time step); matches v2412's
  `movingSource` tutorial.
- OpenFOAM Foundation fvModels `buoyancyForce`, `porosityForce`,
  `actuationDisk`, `rotorDisk` and `phaseLimitStabilisation`, and the
  fvConstraints `fixedTemperature` and `fixedValue`, run as their OpenFOAM
  v1912 fvOptions; Foundation `cellZone { type box|sphere|cylinder|
  containsPoints|lookup; }` zone selections.
- Porosity models accept a coordinate system named from
  `constant/coordinateSystems`; `rotorDisk` accepts `omega` (rad/s) as well as
  `rpm`.
- OpenFOAM 13 `isothermalFilm` solver module (`solver isothermalFilm;`): one-cell-thick liquid film on a `filmWall` patch with delta/alpha transport, surface tension, gravity, wall shear and the `filmContactAngle` gravitational contact-angle force; validated against OpenFOAM 13 to 1e-14 (gate `foundationIsothermalFilm`).
- OpenFOAM 13 MRF cases: relative flux on every boundary face of the zone, `cellZone all`, and the `MRFFreestreamVelocity` condition (rotor2DSRF, mixerSRF match OpenFOAM 13).
- OpenFOAM 13 MRF runs correct the face flux with the absolute face velocity (Uf / rhoUf) on every face instead of zeroing it in the zones (incompressibleFluid, incompressibleVoF, fluid).
- OpenFOAM 13 `entrainmentPressure` (p0 + 0.5 negPart(Un)|Un|, times rho for a pressure in Pa); `MRFnoSlip` turns every face of its patch, also outside the zone's cells.
- OpenFOAM Foundation multi-region cases (`foamMultiRun` with `regionSolvers`) run as chtMultiRegionFoam
  or chtMultiRegionSimpleFoam: `constSolidThermo` solids, `coupledTemperature`, `thermophysicalTransport`
  (eddyDiffusivity `Prt`), `constant/<region>/pRef`, region gravity and the `heatSource` fvModel.
- `#neg` in dictionaries (the negated number or variable).
- `vela splitMeshRegions -defaultRegionName <name>` (OpenFOAM Foundation) names the regions outside every cell zone.
- OpenFOAM 13 `OUForce` fvModel (the random forcing of the
  incompressibleFluid/boxTurb16 tutorial) with its `graphs/<time>/Ek.xy`
  spectrum, matching OpenFOAM 13 to round-off (gate `foundationOUForce`).
- OpenFOAM 13 `VoFTurbulenceDamping` fvModel for incompressibleVoF cases with kEpsilon or kOmegaSST, and OpenFOAM 13's wall-function wall distance (nearest wall face of any wall patch) in incompressible Foundation cases, matching OpenFOAM 13 to round-off (gate `foundationVoFDamping`).
- OpenFOAM 13 `volumeBlockage` in the compressible `fluid` solver and the `solidThermalEquilibrium` fvModel (gate `foundationBlockedChannel`, against OpenFOAM 13).
- OpenFOAM 13 `XiFluid` cases run OpenFOAM 13's b-Xi model: its laminar flame speed and flame wrinkling models, the `bXiIgnited` and `constantbXiIgnition` ignition fvModels with the XiCorr kernel correction, cell zones from `constant/zonesGenerator`, and the transported fuel fraction `fu` of inhomogeneous mixtures. Matches OpenFOAM 13 to 1e-10 on its XiFluid tutorials (gate `foundationXiFluid`).
- The `RaviPetersen` laminar flame speed correlation (v1912 XiFoam and OpenFOAM 13 XiFluid).
- Free-surface inlet and outlet conditions of the interFoam weirOverflow and
  DTCHull tutorials: `variableHeightFlowRateInletVelocity`,
  `variableHeightFlowRate` and `outletPhaseMeanVelocity`, validated against
  OpenFOAM v1912 (weirOverflow tutorial and a 2-D channel, 1e-13 to 1e-9).
- `tableFile` Function1 (a `file` holding a list of `(x y)` pairs), as the
  reactingTwoPhaseEulerFoam steamInjection tutorial's `setTimeStep` uses.
- `tableFile` Function1 entries (table read from a file) in boundary conditions and in `vela decomposePar`/`redistributePar`, written as v1912 writes them; `vela redistributePar -decompose` now honours `startFrom firstTime/latestTime`, and utilities refuse table `interpolationScheme step` as v1912 does.
- `Gauss cubic` gradients (scalar and vector fields) and `Gauss cubic` stress divergence in solidDisplacementFoam and solidEquilibriumDisplacementFoam, so the beamEndLoad tutorial runs with its own schemes; validated against OpenFOAM v1912 to about 1e-13 with a Gauss linear must-fail control.
- Lagrangian clouds: `gradientDispersionRAS` (turbulent fluctuations along `-grad(k)`), matching OpenFOAM v1912 bit
  for bit in the uncoupledKinematicParcelFoam gate.
- reactingHeterogenousParcelFoam runs decomposed (`-parallel`), matching OpenFOAM v1912's decomposed runs (new `parallel` case of the heterogeneous gate).
- reactingParcelFoam hotBoxes runs and is gated (`hotBoxes`, against OpenFOAM v1912, ~1e-11 over 40 steps through the first drips): surface films covering several wall patches (one coupled patch each, in the film and in the parcel-film coupling), the film's upper heat transfer model `mappedConvectiveHeatTransfer` with the gas field `htcConv` and its `convectiveHeatTransfer` condition, gas `mapped` conditions sampling the film region's `Tsf`/`Usf`, and v1912's `coneInjection` in reacting clouds.
- icoReactingMultiphaseInterFoam cases in closed domains (no fixed p_rgh
  level; `pRefCell`/`pRefValue`), validated against OpenFOAM v1912.
- `icoReactingMultiphaseInterFoam`: N incompressible phases sharing one temperature, VOF with MULES and pair-wise compression, species in multi-component phases (carried as volume fractions), Lee mass transfer with latent heat, static and melting solid phases with VollerPrakash interface porosity, surface tension, `maxAlphaDdt`/`maxDi` time-step control; laminar, kEpsilon, Smagorinsky and kEqn. Validated against OpenFOAM v1912 on the inertMultiphaseMultiComponent, evaporationMultiComponent and solidMelting2D tutorials (~1e-9).
- Thermophysical models: the Boussinesq equation of state, and multi-component mixtures of incompressible species (rhoConst, incompressiblePerfectGas, icoPolynomial; hConst or hPolynomial).
- icoReactingMultiphaseInterFoam runs decomposed (`-parallel`): ghost values of the mixture fields are exchanged and the time-step limits, phase-fraction caps and printed statistics are global. Gated against OpenFOAM v1912's decomposed runs.
- sprayFoam (and every v1912 kinematic/reacting cloud) accepts `injectedParticleDistributionInjection`: the particles of an injectedParticle cloud grouped by tag into injectors with their flow rates, resampled positions/velocities and binned size distributions (vofToLagrangian/lagrangianDistributionInjection). Matches OpenFOAM v1912 parcel by parcel (new `injectedParticleDistribution` gate). Restarts are refused, as v1912 cannot read its own saved distributions.
- sprayFoam (and every v1912 kinematic/reacting cloud) accepts `injectedParticleInjection`: an injectedParticle cloud written by `extractEulerianParticles` is injected again particle by particle (vofToLagrangian/lagrangianParticleInjection). Matches OpenFOAM v1912 parcel by parcel (new `injectedParticle` gate, with a restart).
- Cloud output properties no longer carry an empty `phaseChangeModel` block when the phase change model is `none` (as v1912), and the liquids' `defaultCoeffs` switch no longer shows as unread in sprayFoam under `-strict`.
- `vela insideCells <surface> <cellSet>` writes the cellSet of the cells whose centres are inside a closed surface, matching OpenFOAM v1912's insideCells log and set file.
- interFoam runs the `forces` and `forceCoeffs` function objects as OpenFOAM v1912 does (pressure in Pa, viscous stress from the mixture density and effective viscosity, `rho rho` or `rho rhoInf`), so the DTCHull tutorials are no longer refused. Gated against v1912 on laminar and RAS damBreak.
- interIsoFoam cases with the Crank-Nicolson ddt scheme (the v1912
  standingWave tutorial), validated against OpenFOAM v1912 to 1e-9.
- `interIsoFoam` with `gradAlphaNormal yes` (isoAdvector interface normals from the smoothed gradient of alpha, as OpenFOAM v1912), serial, cyclic and decomposed. Validated against OpenFOAM v1912 on damBreak (~4e-10), a skewed 3-D mesh, a cyclic disc and damBreak on 3 processors (~1e-12).
- `interIsoFoam` on moving meshes (solid-body, Laplacian and the other pimpleFoam/interFoam motion solvers, `correctPhi`, `moveMeshOuterCorrectors`) and with adaptive refinement (`dynamicRefineFvMesh`): the isoAdvector advects with the velocity relative to the mesh motion and scales alpha by the old/new cell volumes, as OpenFOAM v1912. Validated against OpenFOAM v1912 on the sloshingTank2D tutorial (~1e-11), a squeezed damBreak tank (~1e-8) and the damBreakWithObstacle refinement tutorial (~1e-11).
- `interIsoFoam` with translational cyclic patches and on decomposed meshes (`-parallel`): coupled faces take the upwind value from across the patch, processor faces exchange their face volumes after the isosurface fluxes and each bounding pass, and the interpolated point values add both sides of a cyclic, as OpenFOAM v1912. Validated on the discInConstantFlowCyclicBCs tutorial (~1e-14) and the damBreak tutorial on 4 processors (~1e-12).
- `interIsoFoam`: two immiscible incompressible fluids with geometric VOF advection by the isoAdvector method (isosurface cell cuts, time-integrated face fluxes, conservative bounding, snapping and clipping, sub-cycles, outer correctors, frozen flow; laminar/RAS/LES; static meshes, serial). Validated against OpenFOAM v1912 on damBreak, discInConstantFlow and a skewed 3-D mesh (~1e-10).
- interIsoFoam runs decomposed cases whose cyclics are split between
  processors (processorCyclic patches), matching OpenFOAM v1912's
  decomposed run (gate case `discCyclicIso`).
- interIsoFoam runs OpenFOAM v2412 cases (`reconstructionScheme` in the alpha solver dictionary): v2412's isoAdvection with the `isoAlpha`, `gradAlpha` and new `plicRDF` reconstructions (PLIC normals iterated from the reconstructed distance function, the `RDF` field written as v2412), and `writeFields` (`interfaceNormal`/`interfaceCentre`), also in compressibleInterIsoFoam. Seven v2412 tutorials agree with v2412; new gate `interIsoV2412` against stored v2412 results.
- `interMixingFoam`: three incompressible fluids, two of them miscible (MULES for the immiscible phase, D23 diffusion between the other two, sub-cycling, laminar/RAS/LES). Validated against OpenFOAM v1912 on its damBreak tutorial (surface tension, adjustable time step, outer correctors, kEpsilon, a restart, ~2e-10).
- MRF zones (`constant/MRFProperties`) in interFoam, interIsoFoam, interMixingFoam, multiphaseInterFoam, driftFluxFoam and compressibleInterFoam cases, as their OpenFOAM v1912 solvers apply them (compressibleInterFoam without moving the zone's walls). Validated against OpenFOAM v1912 by `tests/multiphase/inter_mrf_openfoam_validation.sh` (MRF box cases of each solver, to 1e-14 to 1e-9, and the interFoam mixerVessel2D tutorial).
- `pointHistory` and `writeFreeSurface` function objects (interface tracking), matching OpenFOAM v1912's files.
- Restarts of free-surface tracking (`interfaceTrackingFvMesh`) runs and of
  `backward` moving-mesh `pimpleFoam` runs (reading `U_0`, `Uf_0` and `V0`),
  checked against OpenFOAM v1912.
- `interfaceTrackingFvMesh`: `pointNormalsCorrectionPatches` and free surfaces without a `contactAngle` field (the sloshing2D tutorial), matched to OpenFOAM v1912.
- `interfaceTrackingFvMesh` now runs closed free surfaces with `normalMotionDir`, non-uniform spacing and a soluble or insoluble surfactant (`contaminatedDroplet2D`), with OpenFOAM v1912's finite-area geometry, least-squares surface gradients, point-displacement fit and surfactant transport. Gate `interfaceSurfactant` matches v1912 to about 1e-12. `skewCorrected` interpolation is accepted and evaluated as its inner scheme (with a notice).
- Free-surface tracking meshes (`interfaceTrackingFvMesh`) in `pimpleFoam`
  cases, with the `freeSurfaceVelocity` and `freeSurfacePressure` conditions
  and contact angles, checked against OpenFOAM v1912 on the
  `contactAngleCavity` tutorial.
- The `backward` time scheme on moving meshes in `pimpleFoam`.
- Boundary conditions `fixedInternalValue` (epsilon/omega cells held by the RAS
  models, as OpenFOAM's boundaryManipulate), `mappedFixedInternalValue` and
  `mappedFixedPushedInternalValue` (serial runs), validated against OpenFOAM v1912.
- TDAC tabulation `method ISAT`: VelaCFD's own in situ adaptive tabulation (Pope 1997, Contino et al. 2011), with a binary tree, ellipsoids of accuracy, growth, secondary retrieve and tree ageing and rebalancing. On counterFlowFlame2D_GRI_TDAC it retrieves 98% of the cells and its error against untabulated chemistry is at or below v1912's. New gate `isat`.
- `fixedJumpAMI` and `uniformJumpAMI` on scalar fields over `cyclicAMI` pairs, including rotational and non-matching ones. Validated against OpenFOAM v1912 (gates `pipeFixedJumpAMI`, `pipeFixedJumpAMIRefined`, `pipeUniformJumpAMI`).
- `kinematicParcelFoam` (OpenFOAM v2412): pimpleFoam with a two-way coupled kinematic particle cloud. Matches v2412 to 1e-13, also after a restart.
- `icoUncoupledKinematicParcelDyMFoam`: kinematic particle clouds on moving meshes (`dynamicMeshDict` solid-body or Laplacian motion). Parcels are tracked through tets that move from the old to the new points across the step, with OpenFOAM v1912's cubic moving-tet hit equations, and rebound from moving walls relative to the wall's velocity. Validated against OpenFOAM on a rotating hopper (moving and noSlip walls, restart) to round-off. Parcels cross cyclicAMI patches (untransformed), as OpenFOAM's hitCyclicAMIPatch: and pair collisions on moving meshes (move-collide sub-cycles track through their part of the mesh motion; wall contacts on moving walls): the full mixerVesselAMI2D tutorial matches OpenFOAM to round-off.
- `uncoupledKinematicParcelDyMFoam`: uncoupledKinematicParcelFoam on a moving mesh (validated with a rotating mesh and gradientDispersionRAS).
- Kinematic clouds take the tangential velocity of `fixesValue` walls (e.g. a moving lid) in wall rebounds, as OpenFOAM's `KinematicCloud::patchData` (icoUncoupledKinematicParcelFoam).
- `DPMDyMFoam`: DPMFoam on a moving mesh (laminar continuous phase): the flux of the face velocity `Ucf`, corrected by CorrectPhi and made relative to the mesh motion, moving-mesh time derivatives of the carrier volume fraction, and the cloud tracked through the moving mesh. Validated against OpenFOAM v1912 on the Goldschmidt bed translating (with and without pair collisions) and rotating, to round-off.
- `MPPICDyMFoam`: MPPICFoam on a moving mesh (averaging and isotropy models; packing and damping models are refused on moving meshes, as OpenFOAM v1912 does). Validated against OpenFOAM on the MPPICFoam Goldschmidt tutorial with a translating mesh.
- `sprayDyMFoam`: sprayFoam on a moving mesh (`dynamicMeshDict` motion solvers; refinement is refused): `rhoUf`, CorrectPhi from the divergence of the old mesh, the mesh-relative flux in the pressure equation and `dpdt`, and the spray tracked through the moving cells. Validated against OpenFOAM v1912 on the reduced aachenBomb case with a compressing piston, a translating mesh, a restart and correctPhi off, to round-off.
- Decomposed (`-parallel`) MPPICFoam runs: dual averages summed over the processors sharing a point, the implicit packing flux on processor faces, and corrector moves that continue on the next processor, as OpenFOAM v1912 does (the column tutorial matches OpenFOAM's decomposed run to 4e-15).
- Decomposed DPMFoam runs with `pairCollision`: parcels collide with the parcels and wall faces of neighbouring processors (v1912 `InteractionLists` referred parcels and wall faces); collision records keep the other parcel's `origProc`.
- OpenFOAM 13 clouds (`clouds` fvModel) run decomposed (`-parallel`) with OpenFOAM 13's per-processor random seeds, master-drawn injection positions and per-processor particle ids; gate cases `patchPar` and `sprayPar` in `foundationClouds` compare with stored OpenFOAM 13 `-parallel` results.
- uncoupledKinematicParcelFoam runs decomposed, and cloud functions (patchPostProcessing, particleTracks, particleCollector, facePostProcessing without surfaces, voidFraction, particleErosion, patchCollisionDensity) work in decomposed runs as in OpenFOAM v1912 (gathered master output, per-processor fields and tracks); gate case `parallel` in the uncoupled kinematic gate.
- Lagrangian clouds run decomposed (`-parallel`) as v1912 does (checked on
  sprayFoam and reactingParcelFoam): parcels cross processor boundaries
  mid-step, per-processor random numbers, shared master draws,
  injection-cell ownership by the highest processor, `cellPoint`
  interpolation summed over shared points, and whole-cloud summaries. Gate
  case `aachenBombSpray` compares every processor's parcels with
  OpenFOAM's. Pair collisions and MPPIC clouds stay refused in decomposed
  runs.
- Chemistry: the v1912 `(ir)reversibleLangmuirHinshelwoodReaction` rate (catalytic
  oxidation inhibited by CO, C3H6 and NO), validated with chemFoam against OpenFOAM v1912
  to 3e-13 (new `h2LH` case of the `chem` gate).
- The `laserDTRM` radiation model (a laser beam as discrete transfer rays, OpenFOAM v1912's model of icoReactingMultiphaseInterFoam, also loadable with `libs (laserDTRM)`): Gaussian, GaussianPeak and uniform beams with moving focus and time-varying power, `FresnelLaser`, `Fresnel` and `noReflection` reflection at phase interfaces, the absorbed power `Q` as the energy source and the `DTRMCloud` ray cloud written as v1912 does.
- `localDensityAbsorptionEmission` (absorption and emission weighted by phase fractions looked up by name, e.g. from a `readFields` function object).
- Layer addition and removal (`dynamicMotionSolverTopoFvMesh` with `layerAdditionRemoval` mesh modifiers) and the `displacementLayeredMotion` motion solver in `pimpleFoam`, numbering the changed meshes as OpenFOAM v1912 does and restarting from them; validated against v1912 on the sphereDrop mesh through a layer addition and a removal (gate sphereDropLayers).
- `localBlended` interpolation scheme (OpenFOAM v1912): two schemes blended face by face by the `<field>BlendingFactor` face field.
- `stabilityBlendingFactor` makes its `result` face field, reads `nonOrthoAngle`/`skewness`/`faceWeight` from `constant/` when they are not loaded, supports `switchResiduals` (v1912's PID response to the pressure residual field) and `writeToFile`, and keeps its indicator between executions as v1912.
- `solverInfo` `writeResidualFields` in the SIMPLE incompressible solvers: `initialResidual:<field>` (b - A x of the first GAMG/PBiCGStab solve, as v1912) is made and written.
- Validation gates: the pisoFoam LES `motorBike` tutorial's steady simpleFoam stage (localBlended U with residual-driven blending) and its SpalartAllmarasDDES pisoFoam restart match OpenFOAM v1912 to ~1e-10 and ~3e-8.
- Local time stepping (`localEuler`) across cyclicACMI and cyclicPeriodicAMI patches, and across a
  cyclicAMI pair split between processors, in interFoam, rhoPimpleFoam and rhoCentralFoam.
- Local time stepping in rhoPimpleFoam, rhoCentralFoam and interFoam cases on meshes with cyclic patches and in decomposed runs (processor and processorCyclic patches): rDeltaT smoothing, and interFoam's spread and sweep, cross coupled faces in OpenFOAM's FaceCellWave order. interFoam writes `rDeltaT` with local time stepping, as OpenFOAM does.
- Local time stepping (`localEuler`) across cyclicAMI patches in interFoam and
  rhoPimpleFoam (rhoCentralFoam shares the smoothing): the rDeltaT smoothing, spreading and
  sweeping cross the AMI as v1912's FaceCellWave does.
- `lumpedMassWallTemperature` outside multi-region cases (buoyantPimpleFoam/rhoPimpleFoam fluids, `kappaMethod fluidThermo`): the v1912 buoyantPimpleFoam hotRoom tutorial now runs as shipped.
- `lumpedPointDisplacement` point condition (OpenFOAM v1912 lumpedPointMotion): patches that follow a
  structure of lumped points driven by an external program through files (`system/lumpedPointMovement`,
  forces and moments out, positions and rotations in, lock-file handshake). Validated against OpenFOAM
  v1912 on the building tutorial's set-up, both runs driven by OpenFOAM's own `lumpedPointMovement -slave`.
- `vela lumpedPointZones`, `vela lumpedPointForces` and `vela lumpedPointMovement` (including `-slave`, the external program of a running lumpedPointDisplacement case): OpenFOAM v1912's lumpedPoint tools, with VTP files and printed forces identical to v1912's on the building tutorial.
- `mappedFixedInternalValue` and `mappedFixedPushedInternalValue` run decomposed (sampled cells on
  other processors are exchanged), validated against OpenFOAM v1912 `-parallel`.
- mdFoam / mdEquilibrationFoam on meshes with translational cyclic patches (the periodicCubeArgon and periodicCubeWater tutorials): molecules cross the patches and interact with the periodic images of the others, and the start-up overlap removal works across them, as OpenFOAM v1912's referred interaction lists. Gate cases in the md gate.
- `vela modifyMesh`: OpenFOAM's modifyMesh (boundary cutting, cell-to-pyramid splitting and edge collapsing), matching v1912's log and mesh.
- `vela moveDynamicMesh`: moves the mesh of `constant/dynamicMeshDict` over time without a flow, as OpenFOAM v1912's utility (points, `meshPhi` and the motion solver's fields; validated on movingCone).
- `vela moveMesh` and `vela moveEngineMesh`: OpenFOAM's mesh-motion utilities (the motionSolver of dynamicMeshDict alone; the layered engine mesh of engineGeometry), validated against v1912 (moveEngineMesh bit-identical on freePiston).
- Moving meshes with sliding `cyclicACMI` pairs (the oscillatingInletACMI2D tutorial, serial): the wall functions' ACMI weights follow each move and old-time velocities are interpolated across AMI pairs with the new weights, matching OpenFOAM v1912 to 1e-10.
- MPPICInterFoam runs decomposed (`-parallel`), matching OpenFOAM v1912's decomposed runs (new `parallel` case of the MPPICInterFoam gate).
- `MPPICInterFoam`: two immiscible incompressible fluids (VOF) carrying a two-way coupled MPPIC particle cloud, with
  the carrier volume fraction in the alpha, momentum and pressure equations, a kEpsilon/kOmegaSST phase model of the
  mixture and the cloud's `interface` particle force. Validated against OpenFOAM v1912 on the twoPhasePachuka
  tutorial's physics (`tests/lagrangian/mppic_inter_validation.sh`).
- MULES (explicit and corrector forms) accepts a per-cell density of the transported quantity.
- MRF zones in cases with cyclic, processor and processorCyclic patches, including zones cut by processor patches in decomposed runs (all solvers with MRF). Validated against OpenFOAM v1912's decomposed runs on mixerVessel2D (simpleFoam and pimpleFoam) and a reacting bubble column, and on a reacting bubble column with cyclic side walls next to the zone.
- Multi-world runs (OpenFOAM v2412 `-world`): several cases started together with `mpirun -app`, coupled through `mappedMixedField` patches with `sampleWorld` (face-area-weighted AMI between non-matching faces). Matches v2412's laplacianFoam multiWorld1/multiWorld2 tutorials to 1e-15; gate `multiWorld`.
- `multiphaseInterFoam` and `interPhaseChangeDyMFoam` cases on moving meshes
  (solid-body and mesh-motion solvers, correctPhi with `pcorr`), validated
  against OpenFOAM v1912 to about 1e-11. `multiphaseInterDyMFoam` is
  accepted as an alias of `multiphaseInterFoam`.
- `energyTransport` function object in its multiphase form (`phaseThermos`,
  mass flux `rhoPhi`, phase-weighted Cp and kappa) with a `viscousDissipation`
  fvOption, as used by the multiphaseInterFoam mixerVessel2D tutorial;
  validated against OpenFOAM v1912 (T - 300 to 2e-11).
- multiphaseEulerFoam cases run with the `CrankNicolson` ddt scheme,
  matching OpenFOAM v1912 to round-off on the bubbleColumn and
  damBreak4phase tutorials (CrankNicolson 0.9, ~1e-9), including v1912's
  per-use advance of each `ddt0(...)` and `ddtCorrDdt0(...)` field and its
  alpha sub-cycle resetting the phase fractions' old-old levels. Restarts
  read and write the `ddt0(...)`, `ddtCorrDdt0(...)`, `U.<phase>_0`,
  `alpha.<phase>_0` and `phi.<phase>_0` files, in both directions with
  OpenFOAM; the phase fluxes are written `oriented` with the phase model's
  patch types, as for twoPhaseEulerFoam.
- multiphaseEulerFoam cases accept alpha sub-cycles together with several outer correctors, with OpenFOAM v1912's first-step old-level quirk.
- multiphaseEulerFoam cases accept field relaxation of `p_rgh`, as OpenFOAM v1912 applies it after the phase fluxes.
- `multiphaseInterFoam` accepts `CrankNicolson` for the momentum `ddt` on static and moving meshes, validated against OpenFOAM v1912 (damBreak4phaseCN, damBreak4phaseShaken, damBreak4phaseShakenCN).
- `multivariateSelection` accepts `linearUpwind` per field, which OpenFOAM v1912 treats as upwind there (only each scheme's limiter is used): the oppositeBurningPanels fireFoam tutorial runs with its own schemes.
- Cases written for newer OpenFOAM releases are read (docs/openfoam-versions.md): v2412's streamLine `direction`, meshes in a time directory, Function1 tables from a file, `<system>`/`<constant>` file names, `multivariateSelection` for species, wall-function `blending stepwise`, `sets` and fvOptions `sources` dictionaries, planes without `planeType`, relaxation factors as Function1s, `mu`/`sigma` normal distributions, `volumeUpdateMethod`, `fanCurve`, environment variables in file names, `hConst`/`eConst` sensible references (`Tref`), bare-size empty lists, `patchProbes` `patch` and `wallShearStress` `writeFields`; OpenFOAM Foundation cases (`solver <module>` mapped to the matching application, `physicalProperties`, `momentumTransport`, `system/functions`, the new `setFieldsDict` zones, `hf`, values with units such as `[mm]` or `[rpm]`, steady controls in `PIMPLE`, and the `fvModels`/`fvConstraints` types with an fvOptions equivalent), with a validation gate against OpenFOAM.
- More cases from newer OpenFOAM releases run unchanged: v2412 library names, solar-load model names,
  `multiphaseEuler::alphaContactAngle`, and entries OpenFOAM itself never reads (probes `name`,
  scalarTransport `write`, `enabled` in function-object fvOptions, alpha controls left in `PIMPLE`) no
  longer fail `-strict`.
- OpenFOAM Foundation VoF cases (incompressibleVoF, incompressibleMultiphaseVoF): per-phase
  `physicalProperties.<phase>` with `phaseProperties`, the `interfaceCompression` scheme, the new alpha
  controls (`nCorrectors`, `nSubCycles`, `MULES { nIter }`), `contactAngleProperties`, and
  `surfaceFieldValue` with `patch <name>`.
- `nonEquilibriumReversiblethirdBodyArrheniusReaction` (CHEMKIN `REV` on third-body reactions), with separate forward and reverse efficiencies: the chemFoam ic8h18 and nc7h16 tutorials now run.
- reactingMultiphaseEulerFoam cases: interface-composition phase change (`interfaceCompositionPhaseChangeMultiphaseSystem`; saturated and Henry compositions, spherical and Frossling mass transfer, one interface temperature per phase pair), in pU and faceMomentum runs (validated against OpenFOAM v1912 on a three-phase column where water evaporates into the air, ~5e-9).
- reactingMultiphaseEulerFoam cases: the population balance with several velocity groups (`populationBalanceMultiphaseSystem`): size groups move between velocity-group phases, and the transferred mass (`pDmdt`) enters the pressure, momentum and energy equations (validated against OpenFOAM v1912 on a three-phase bubbleColumnPolydisperse to ~1e-7).
- reactingMultiphaseEulerFoam cases: multi-component phases (`multiComponentPhaseModel`, `reactingPhaseModel`) with their species equations, in pU and faceMomentum runs (validated against OpenFOAM v1912 on a three-phase bubble column with an air/H2O gas to ~1e-7).
- `vela objToVTK`: convert an OBJ line file to legacy VTK, matching OpenFOAM v1912 byte for byte.
- OpenFOAM 13 `fanPressureJump` cyclic condition: the jump from a `fanCurve` of the total volumetric flow rate, or from the backwards-compatible `jumpTable` of the face velocity, with `reverse`; negative jumps clip to zero. OpenFOAM 13 `polynomial` coefficients written as `List<scalar> N(...)` are read. The incompressibleFluid/TJunctionFan tutorial now matches OpenFOAM 13.
- OpenFOAM 13 `mover { motionSolver motionSolverList; solvers { ... } }`: the listed solid-body (and one six-DoF body) motion solvers each move their zone's points and their displacements add up, as in OpenFOAM 13; the incompressibleVoF/mixerVesselHorizontal2D tutorial now runs. Point fields accept OpenFOAM 13's `internal` constraint patches (movingCone's Laplacian mover matches OpenFOAM 13). Gate `foundationMotionSolverList`.
- OpenFOAM 13 `foamMultiRun` cases with `multicomponentFluid` regions (next to films and solids): the region solves its species with the energy's multivariate scheme and unity-Lewis diffusion, as OpenFOAM 13 does. Film `filmContactAngle` walls take the `constant` contact angle. Gate `foundationMulticomponentRegion`.
- OpenFOAM Foundation `#calc` expressions (scalars, vectors, tensors, typed `$<type>` variables), `#includeConstraint` limit templates, the `UnMean` form of outletPhaseMeanVelocity, and OpenFOAM 13's alphat timing in steady fluid cases.
- `vela createZones`: OpenFOAM 13's createZones (`system/createZonesDict`
  zone generators: box, sphere, cylinder, annulus, containsPoints, lookup,
  face, plane, point, union, difference, surface). Zone files are identical
  to OpenFOAM 13's for every generator (gate `createZones`) and for the
  createZones calls of 11 OpenFOAM 13 tutorials.
- Zone files in OpenFOAM 13's form (no `type`, face zones without a
  flipMap) are read.
- `vela createBaffles` runs OpenFOAM 13 dictionaries (`owner`/`neighbour`,
  `type surface`, `fields`, `.orig` fields, OpenFOAM 13 cyclic ordering and
  zone mapping); the mesh matches OpenFOAM 13's on the filter tutorial.
- Named dimension sets of OpenFOAM 13 (`[velocity]`, `[pressure]`, ...)
  are read.
- OpenFOAM Foundation mapped patches (`mapped`, `neighbourRegion`/`neighbourPatch`, `transformType` none/translational/computed) and the `mappedValue` condition (with `samePatch`); Foundation CHT cases with split regions now run.
- OpenFOAM Foundation `multiphaseEuler` cases (`momentumTransfer`, `heatTransfer`, `a_dispersedIn_b` interfaces, named `continuous`/`segregated` blending, aspect ratios inside the models, `diameterModel none`, group-free scheme names) run as reactingMultiphaseEulerFoam, flagged approximated; gate `foundationMultiphaseEuler`.
- OpenFOAM 13 non-conformal couples (`nonConformalCyclic`) run as cyclicAMI pairs of their original patches (approximated), with the `movingWallSlipVelocity` condition, the `cylindrical` function object and `#includeFunc fieldAverage(...)`; mixerVessel2D now runs.
- OpenFOAM 13 `shockFluid` forms: PIMPLE outer correctors, OpenFOAM 13's time-step rule, the lazily created first-step K old time, rho*U rebuilt for the fluxes, the split viscous stress with nu = mu/(psi p), alphat at transport prediction, `psi`/`mu` field names and `transportCorrectionFinal`; obliqueShock, shockTube and LadenburgJet60psi now match OpenFOAM 13, new gate `foundationShockFluid`.
- OpenFOAM Foundation `solidBodyMotionFunction sixDoFMotion` (translation and rotation Function1s about CofG) and the Foundation `columns (x y)` entry of `table` Function1s read from a tuple file; sloshingTank3D6DoF matches OpenFOAM 13 to 2e-11, gate case `tank6dof` in `foundationTutorialForms`.
- OpenFOAM 13 incompressibleVoF tutorials: the OpenFOAM 13 `dynamicMeshDict` layout (`mover`), `nAlphaSubCycles` as a Function1, `contactAngle` and `MRFnoSlip` walls, the Foundation injection default `uniformParcelSize nParticle`; gate `foundationTutorialForms` (moving tank, sub-cycled static tank, MRF annulus) against OpenFOAM 13.
- `vela orientFaceZone <zone> '(x y z)'` orients a faceZone's flipMap so that the point lies outside it, matching OpenFOAM v1912's orientFaceZone log and faceZones file.
- overInterDyMFoam floatingBodyWithSpring: a `solvers` list of motion solvers in `dynamicMeshDict` (solidBody parts and one sixDoFRigidBodyMotion body, each moving its `cellSet` or `cellZone`), the `drivenLinearMotion` solid-body function driven by a body's published `CofGvelocity`, the six-DoF `plane` constraint, and the `variableHeightFlowRate` boundary condition. Validated against OpenFOAM v1912 on the coarsened tutorial to 0.1 s (tests/multiphase/over_inter_openfoam_validation.sh).
- `overLaplacianDyMFoam`: laplacianFoam's `T` equation on a moving overset mesh, matching OpenFOAM v1912's heatTransfer tutorial to 1e-12.
- `overPotentialFoam`: potential flow on overset meshes (inverseDistance and cellVolumeWeight stencils), matching OpenFOAM v1912's cylinder tutorial run with the inverseDistance stencil.
- Overset `oversetInterpolation { method leastSquares; }`: least-squares donor weights on the inverseDistance stencil, as in v1912 (overPotentialFoam cylinder tutorial matches to ~1e-11).
- Overset meshes in decomposed runs (`-parallel`) for every overset solver: the stencil is built on the undecomposed mesh on each processor, remote donors are exchanged and couple the matrices as one-sided processor interfaces, so a decomposed run matches the serial one to round-off (simpleRotor on 2 processors matches OpenFOAM v1912's decomposed run to 1e-11). The "Overset analysis" lines count interpolated cells by where their donors are, as OpenFOAM's do.
- overInterDyMFoam: `rigidBodyMotion` body trees on nested overset zones (a hull with propeller and rudder child bodies turned by `prescribedRotation`, after the boatAndPropeller tutorial); the body forces use the velocity gradient interpolated at the acceptor cells, as OpenFOAM v1912 does. Validated against v1912 by the new hullPropellerRudder gate (~7e-11).
- `facePostProcessing` cloud functions write their zone surfaces (`surfaceFormat vtk`) in decomposed (`-parallel`) runs, merged on the master as OpenFOAM v1912 does (byte-identical in the `uncoupledKinematic` gate).
- Lagrangian clouds run the `particleCollector` cloud function (polygon, polygonWithNormal and concentricCircle modes) with OpenFOAM v1912's log, `.dat`, `.vtp` and output-properties results, restarts included.
- The `particleTracks` cloud function writes the `<cloud>Tracks` sample clouds as OpenFOAM v1912 does (transient kinematic, thermo and reacting multiphase clouds).
- `vela particleTracks` writes the tracks of a cloud's parcels to a legacy VTK file, matching OpenFOAM v1912's particleTracks.
- `surfaces` function object: `type patchInternalField` sampled surfaces
  (normal or uniform offset, with or without `interpolate`), matching
  OpenFOAM v1912; pisoFoam LES pitzDaily now runs under `-strict`.
- The `patchPostProcessing` cloud function writes its `<patch>.post` parcel samples as OpenFOAM v1912 does (kinematic, thermo and reacting clouds, transient and steady).
- `vela pdfPlot` samples a distribution model (RosinRammler, normal, uniform, exponential, general) and writes its histogram graph and samples, matching OpenFOAM v1912's pdfPlot output.
- `vela PDRMesh` removes the blocked cells of a PDRFoam case and turns its face sets into wall and cyclic baffles (system/PDRMeshDict), with the fields and sets mapped, matching OpenFOAM v1912's PDRMesh.
- The `phaseForces` function object (drag, virtual mass, lift, wall lubrication and turbulent dispersion force fields of a phase) in reactingTwoPhaseEulerFoam cases, and in reactingMultiphaseEulerFoam cases for phases in a single phase pair.
- PIMPLE `residualControl` in PDRFoam and rhoPimpleFoam, with OpenFOAM v1912's pimpleControl semantics: from the second outer iteration the last initial residual of each listed field is checked against `tolerance` (and `relTol` of the first, stored at iteration 2); when all pass, that iteration is the final one ("PIMPLE: converged in N iterations").
- `Gauss pointLinear` gradients (OpenFOAM v1912 pointLinear: linear face values plus the correction from the cell-to-point interpolated values, area-weighted over the face's triangles), on uncoupled meshes. It was evaluated as `Gauss linear` before.
- Validation gate: the PDRFoam `pipeLattice` tutorial (PDRblockMesh, PDRsetFields, refineHexMesh, setFields; 8 steps through ignition) matches OpenFOAM v1912.
- Mesh-motion point conditions `uniformInterpolatedDisplacement`, `surfaceSlipDisplacement`, `sixDoFRigidBodyDisplacement` and `uncoupledSixDoFRigidBodyDisplacement` for the Laplacian motion solvers, matching OpenFOAM v1912 (gate `pointMotionBC`).
- `vela polyHexcoreMesh` (experimental): Vela's own octree hex-core mesher
  with cut-cell polyhedral walls, agglomeration of small cut pieces and
  prism layers (`addLayers`), configured by `system/polyHexcoreMeshDict`.
  Design in docs/meshing.md; checked by a checkMesh, volume, layer
  coverage and determinism gate.
- The `solidification` porosity model (OpenFOAM v1912 `porosityModels::solidification`): an isotropic drag `alpha*rho*D(T)` with `D` a Function1 of the temperature, in `explicitPorositySource` and in `constant/porosityProperties` (both pressure modes of rhoPorousSimpleFoam). Validated against v1912 in the fvOptions gate (rhoSimpleFoam, rhoPimpleFoam) and the rhoPorousSimpleFoam gate, about 1e-11.
- `vela postChannel` averages channel-flow statistics (UMean, UPrime2Mean, pPrime2Mean) over the mesh layers into `graphs/<time>`, matching OpenFOAM v1912's postChannel log and graph files (raw, gnuplot, xmgr, jplot).
- `vela postProcess`: OpenFOAM's postProcess utility (function objects named with `-func`/`-funcs`, `system/<name>` dictionaries, `-time`/`-latestTime`/`-noZero` with OpenFOAM's nearest-time selection) without a solver, matching OpenFOAM v1912's fields, tables and log.
- Boundary conditions `pressureInletVelocity`, `pressureInletUniformVelocity`,
  `pressureDirectedInletVelocity`, `pressureDirectedInletOutletVelocity`,
  `pressureNormalInletOutletVelocity`, `rotatingPressureInletOutletVelocity`,
  `rotatingTotalPressure` and `plenumPressure`, matching OpenFOAM v1912
  (gate `tests/solvers/pressure_inlet_validation.sh`).
- fireFoam: `pyrolysisModel thermo` (an inert `heSolidThermo` `pureMixture` panel, heat conduction only, as v1912's
  compartmentFire), `externalWallHeatFluxTemperature` (`mode coefficient`) on the pyrolysis region's patches, and
  mapped region/gas patches with offsets (a panel extruded from an internal baffle). Pyrolysis gate case
  oppositeBurningPanelsThermo matches OpenFOAM v1912 to ~1e-12.
- Radiation submodels from OpenFOAM v1912: `constantScatter` (P1), the `mixtureFractionSoot` soot field (fireFoam), `multiBandAbsorptionEmission` (P1 and fvDOM) and `wideBandAbsorptionEmission` (fvDOM, with per-band black-body fractions and heat-release emission).
- Euler-Euler kinetic theory: the `Syamlal` viscosity and conductivity, `SyamlalRogersOBrien` granular pressure, `CarnahanStarling` radial distribution and `Schaeffer` friction models, and the `JohnsonJacksonParticleSlip` and `JohnsonJacksonParticleTheta` wall conditions, so the reactingTwoPhaseEulerFoam RAS LBend tutorial runs (validated against OpenFOAM v1912 to ~1e-9 on four variants).
- reactingTwoPhaseEulerFoam cases: the population balance (`populationBalanceTwoPhaseSystem`, `velocityGroup` diameters) with the v1912 coalescence (CoulaloglouTavlarides, constant, hydrodynamic, Luo, PrinceBlanch, LehrMilliesMewes), breakup (exponential, powerLaw, LaakkonenAlopaeusAittamaa), daughter, binary breakup (LuoSvendsen, LehrMilliesMewes, powerLawUniformBinary), drift (densityChange, constant) and constant nucleation models, so the RAS bubbleColumnPolydisperse tutorial runs (validated against OpenFOAM v1912 to ~1e-9).
- reactingTwoPhaseEulerFoam cases: `reactingPhaseModel` phases with finite-rate chemistry (`chemistryProperties.<phase>`) and the `laminar` or `PaSR` combustion model (`combustionProperties.<phase>`), so the RAS bubbleColumnEvaporatingReacting tutorial runs (validated against OpenFOAM v1912 to ~1e-10).
- reactingTwoPhaseEulerFoam's `CrankNicolson` ddt scheme also covers
  multi-component phases (species equations, including the residual-alpha
  terms) and thermal and interface-composition phase change, matching
  OpenFOAM v1912 on the bubbleColumnEvaporating and steamInjection tutorials
  (~2e-9 or better). Restarts read and write `<specie>.<phase>_0` and the
  species `ddt0(...)` files.
- `reactingHeterogenousParcelFoam`: reactingParcelFoam with a heterogeneous reacting cloud, solid parcels whose
  components react with the carrier's O2 (`MUCSheterogeneousRate`, e.g. magnetite oxidising to hematite). Solids with
  `defaultCoeffs no` read their properties from `<name>Coeffs`. Matches OpenFOAM v1912 to 1e-13 on the rectangularDuct
  tutorial (`tests/lagrangian/heterogeneous_validation.sh`).
- Local time stepping (`localEuler`) for reactingFoam, rhoReactingFoam, rhoReactingBuoyantFoam, reactingParcelFoam and coalChemistryFoam, following v1912's `setRDeltaT.H` (flow, temperature and composition time scales, smoothing, damping, per-cell chemistry integration with `maxIntegrationTime`); validated on the counterFlowFlame2DLTS tutorials and simplifiedSiwek.
- reactingParcelFoam skips inactive clouds (`solution { active no; }`) as OpenFOAM does, and prints `PIMPLE: iteration 1` with one outer corrector, as v1912's log.
- Lagrangian parcels reflect off symmetry and symmetryPlane patches (OpenFOAM's `hitSymmetryPatch`) instead of stopping the run.
- reactingMultiphaseEulerFoam cases with single-component compressible
  phases run with the `CrankNicolson` ddt scheme (laminar, without MRF,
  faceMomentum or phase change), matching OpenFOAM v1912 on the laminar
  bubbleColumn tutorial (one or two alpha sub-cycles) and a three-phase
  column (~3e-9). Restarts read and write the scheme's `ddt0(...)` and `_0`
  files in both directions with OpenFOAM.
- reactingFoam accepts the `radiation` fvOption (OpenFOAM v1912's SandiaD_LTS tutorial): the radiation model's energy source is added to the energy equation. P1 now accepts `greyMeanAbsorptionEmission` (per-cell absorption from CO2/H2O-style species polynomials, emission `EhrrCoeff Qdot`). Validated against OpenFOAM v1912 to about 1e-11 by the new `radiationFvOption` gate.
- fvOptions read the `libs` entry (VelaCFD has the implementations built in), so `-strict` no longer stops on it.
- reactingTwoPhaseEulerFoam cases with two single-component compressible
  phases run with the `CrankNicolson` ddt scheme (laminar, without
  faceMomentum, IATE or phase change), matching OpenFOAM v1912 on the
  laminar bubbleColumn tutorial with e or h energy (CN 0.5, ~5e-8 at 0.1 s,
  the size of v1912's own sensitivity there). Restarts read and write the
  `ddt0(...)`, `U.<phase>_0`, `alpha.<phase>_0`, `p_rgh_0` and `p_0` files,
  in both directions with OpenFOAM.
- `vela redistributePar -decompose|-reconstruct`: decomposes and reconstructs a case file for file as OpenFOAM v1912's redistributePar (procAddressing, processorCyclic tags, library patch types in their written form, parallel hierarchical splits).
- `vela refineMesh` accepts `coordinateSystem fieldBased` (per-cell direction fields, applied in the order listed, inherited by split cells) as OpenFOAM v1912 does.
- `vela refineMesh` now does OpenFOAM's hexRef8 refinement (three directions with
  `useHexTopology`, or all cells of a 3-D mesh), also on meshes refined before;
  identical to v1912, including the throttle3D tutorial.
- `vela refineWallLayer` splits the cells next to the given patches at a fraction of the edges leaving them, matching OpenFOAM v1912's refineWallLayer log and mesh (patch groups, `-useSet`, `-overwrite`).
- `vela refinementLevel`: refinement levels of a refined cartesian mesh from cell volumes (volume-bin cellSets, refinementLevel field, 2:1 refCells), matching OpenFOAM v1912.
- Laplacian mesh motion across `cyclicAMI` patches and motion fields that override a coupled patch with a plain condition (`patchType cyclicAMI; type fixedValue;`), the `solidBodyMotionDisplacement` point condition and `uniformFixedValue` cell-motion conditions: the relativeMotion (box2D) tutorial runs and matches OpenFOAM v1912.
- `vela removeFaces` removes the faces of a faceSet by merging the cells on both sides, with mapped volume fields, matching OpenFOAM v1912's removeFaces.
- Restarts with a `CrankNicolson` time scheme now match OpenFOAM v1912: pimpleFoam, rhoPimpleFoam, buoyantBoussinesqPimpleFoam and interFoam write the scheme's `ddt0(...)` and `ddtCorrDdt0(...)` fields as v1912 does and read them back on a restart (off-centred from the first step), so either code restarts from the other's output. Before, the scheme restarted afresh (U up to ~3% off v1912 in damBreak). The `restart` gate covers them.
- rhoPimpleFoam accepts `CrankNicolson` on moving meshes (not with adaptive refinement), following OpenFOAM v1912: volume-weighted `ddt0` fields, the off-centred mesh flux shared with movingWallVelocity walls, and the face-momentum flux correction. Validated by cavityStretchedCN, cavityEStretchedCN and boxFastWallCN.
- `rigidBodyMotion` and `sixDoFRigidBodyMotion`: `symmetryPlane`
  pointDisplacement conditions, with v1912's edge constraints where
  symmetry planes meet (interFoam RAS DTCHullMoving now runs); gate case
  floatingObjectRigidBodySymmetry.
- rigidBodyMotion with several bodies in a tree (bodies attached to other bodies, each with its own patches and joints), the `prescribedRotation` restraint and `nIter`, validated against OpenFOAM v1912 (tests/solvers/openfoam_validation.sh).
- `vela rotateMesh`: rotates the mesh points and the vector and tensor fields of every time from one vector onto another, matching OpenFOAM v1912 (time selection, field order, 10-digit output).
- `rotatingMotion` with a time-varying `omega` (table and polynomial Function1s, integrated over time as OpenFOAM v1912 does); new mixerVesselAMI2DSpinUp/Polynomial gates.
- `vela selectCells`: OpenFOAM's selectCells (cellSets of cells cut by, inside or outside a surface, with the hanging-cell and connectivity clean-up), matching v1912's log and sets.
- `semiPermeableBaffleMassFraction` and `semiPermeableBaffleVelocity` boundary conditions (OpenFOAM's `semiPermeableBaffle` library, used by the reactingFoam `membrane` tutorial): species cross a baffle pair at the rate `c*magSf*(Y - Y of the other side)` and the baffle velocity carries their summed flux. Validated against OpenFOAM v1912 reactingFoam on a baffled 2-D channel. Serial runs only.
- The `setFlow` function object's `rotation`, `vortex2D` and `vortex3D` modes (as v1912, quirks included), so the interIsoFoam discInReversedVortexFlow, notchedDiscInSolidBodyRotation and sphereInReversedVortexFlow tutorials run. Validated against OpenFOAM v1912.
- `vela setSet -batch <file>`: OpenFOAM's setSet in batch mode (set commands with positional source arguments, zone sets, the time command, `-loop`, time selection, VTK output of every written set), matching v1912's logs, sets, zones and VTK files.
- `vela setsToZones`: makes point, face and cell zones from the sets of the same name (flip maps from `<set>SlaveCells`, `-noFlipMap`), matching OpenFOAM v1912 including its set order and log.
- simpleReactingParcelFoam (`vela` with `application simpleReactingParcelFoam`):
  a steady compressible reacting carrier with a steady two-way coupled
  reacting parcel cloud (`calcFrequency`, `maxTrackTime`, relaxed sources,
  sources read back on restart), validated against OpenFOAM v1912 on the
  verticalChannel tutorial's physics (`tests/lagrangian/simple_reacting_validation.sh`).
- `stochasticDispersionRAS` and the `general` size distribution for
  reacting parcel clouds.
- `simpleSprayFoam`: simpleReactingParcelFoam with a spray cloud tracked in steady mode (patch or manual injection,
  evaporation, ReitzDiwakar breakup). Validated against OpenFOAM v1912 in `tests/lagrangian/simple_reacting_validation.sh`
  (spray case).
- `vela singleCellMesh` now accepts meshes with cyclic patches (kept as read, as OpenFOAM does).
- `vela singleCellMesh` now writes patch types from controlDict `libs` in their library form and evaluates `flowRateInletVelocity` without a value, as OpenFOAM does (10 more tutorials identical).
- `vela singleCellMesh` writes the mesh with all internal faces removed to region `singleCell` and maps the volume fields onto it, matching OpenFOAM v1912's singleCellMesh log, mesh, maps and fields.
- Six-DoF `point` and `orientation` constraints (sixDoFRigidBodyMotion), validated against OpenFOAM v1912 (tests/solvers/openfoam_validation.sh).
- The `sizeDistribution` function object (number and volume density, number concentration and moments of a reacting Euler population balance), as in the bubbleColumnPolydisperse tutorial.
- `vela snappyHexMesh` (castellation and snapping): castellated meshes refined by feature edges, box, sphere, cylinder and closed triangulated shells and by sphere and triangulated (STL/OBJ) refinement surfaces (with curvature refinement; surface line searches walk OpenFOAM's octree, so coincident surfaces pick the same patch), with removal beyond the surfaces, baffles, boundary face merging, problem-cell handling and free-standing baffle merging, then snapping to the surfaces (patch smoothing, displacement smoothing with quality scale-back, implicit, explicit and multi-region feature attraction from edgeMesh or extendedFeatureEdgeMesh features, repatching, symmetry and symmetryPlane patches, `scalarLevels` fields), identical to v1912 on the compartmentFire, sloshingCylinder, cavitatingBullet, simpleCarSolarPanel, flange, injectorPipe, motorBike (serial), cyclone, aeroFoil (background and aeroFoil), wingMotion and windAroundBuildings (snapped) tutorials, surface zones (faceZone/cellZone, castellated and snapped through zone baffles: snappyMultiRegionHeater, membrane, mixerVesselAMI, rotorDisk; `locationsInMesh` cellZones with faceZones between them: chtMultiRegionFoam snappyMultiRegionHeater; `faceType boundary` and `baffle` and free-standing zone faces: rotatingFanInRoom, annularThermalMixer; searchableBox and searchableCylinder refinement surfaces and 2-D (empty) snapping: box_snappyHexMesh; searchableSurfaceCollection geometries of scaled, moved analytic surfaces: iglooWithFridges) and 49 shell, surface, feature and snapping variants, then layer addition (`addLayersControls` with the displacementMedialAxis mover: aeroFoil with 3 wing layers, wingMotion, motorBike with layer sets and fields, flange; faceZones with layers on both sides, 2-D meshes and `castellatedMesh false`: addLayersToFaceZone; coupled patches and relaxed iterations are refused for now), and gap refinement (`gapLevel`/`gapMode` on surfaces, regions and shells) with `blockLevel` gap blocking (gap_detection, opposite_walls and 3 variants), directional refinement (`levelIncrement` shells, OpenFOAM's cell cutter: aerofoilNACA0012_directionalRefinement, iglooWithFridgesDirectionalRefinement and variants), `locationsOutsideMesh` checks, and single-precision builds refuse snappyHexMesh.
- `solidFoam` (OpenFOAM v2412): energy transport in a single solid region, PIMPLE or SIMPLE, with `betavSolid` and fvOptions, on static meshes. Validated against v2412 and, in CI, against a one-solid-region `chtMultiRegionFoam` case of v1912.
- `solverSelection auto|exact` (fvSolution solver entry, or `VELA_SOLVER_SELECTION`): with `auto`, now
  the default, GAMG pressure solves switch on `krylovAcceleration` (symmetric systems of at least 10000
  cells solved to `relTol` 0.02 or tighter, as PIMPLE's p and pFinal) and magnitude face weights (from
  2 million cells), reported as a notice. Smaller or looser systems keep OpenFOAM's iteration path bit
  for bit; `solverSelection exact;` restores it everywhere.
- `sonicLiquidFoam` cases run decomposed (`-parallel`) and with coupled patches; the decomposed decompressionTank tutorial matches OpenFOAM v1912's parallel run to 2e-12.
- `vela splitCells`: OpenFOAM v1912's splitCells (cells whose faces meet at more than a feature angle split pass after pass: hexahedra into prisms or by the plane through the edge with `-geometry`, `-tol`, `-set`, `-overwrite`, zones kept), identical meshes and cutSets.
- `vela splitMesh` detaches a faceSet into a master/slave patch pair with an attachDetach membrane zone, matching OpenFOAM v1912's splitMesh.
- Decomposed runs accept cyclicPeriodicAMI pairs split between processors,
  including those whose periodic cyclic is itself split (gate case
  oscillatingInletPeriodicAMI2D, 1e-9 from OpenFOAM v1912 -parallel).
- Spray clouds support the `blobsSheetAtomization` and `LISA` atomization models (liquid-core parcels), validated against OpenFOAM v1912 on the aachenBomb tutorial.
- sprayDyMFoam and engineFoam run decomposed (`-parallel`), matching OpenFOAM v1912's decomposed runs (new `parallel` cases of their gates).
- Spray clouds (`sprayFoam`, `simpleSprayFoam`) support the `TAB` (both `SMDCalculationMethod`s), `ETAB`, `PilchErdman`, `ReitzKHRT` and `SHF` (child parcels) breakup models, validated against OpenFOAM v1912 on the aachenBomb tutorial.
- Cloud functions on steady clouds (simpleReactingParcelFoam, simpleCoalParcelFoam, local time stepping):
  `particleTracks` (the verticalChannel tutorial's), `particleErosion`, `patchCollisionDensity` and
  `particleCollector` now write their output as OpenFOAM v1912 does for steady clouds, instead of being
  ignored. `facePostProcessing` stays ignored on steady clouds (OpenFOAM v1912 crashes on it).
- simpleReactingParcelFoam, simpleSprayFoam and simpleCoalParcelFoam run decomposed (`-parallel`), matching OpenFOAM v1912's own decomposed runs (new `parallel`/`parallelSpray` gate cases).
- `vela steadyParticleTracks` writes per-time VTK tracks of a cloud's parcel samples with their fields, matching OpenFOAM v1912's steadyParticleTracks.
- `vela stitchMesh` now maps per-face patch entries other than `value` (for example a mixed `refValue`) on partially stitched patches, and writes them as empty lists on emptied patches, as OpenFOAM does.
- `vela stitchMesh` now couples non-matching patches like OpenFOAM v1912's slidingInterface (`-integral`, the command-line default, `-partial`, `match integral|partial` in stitchMeshDict, `-toleranceDict`), including the simple-cube1 tutorial; its `meshPhi` now holds OpenFOAM's swept volumes and `uniform/time` is written at write times.
- `vela stitchMesh` joins perfectly aligned patch pairs (`-perfect` or stitchMeshDict `match perfect`), matching OpenFOAM v1912's stitchMesh with perfectInterface; sliding-interface matches are refused.
- `vela surfaceAdd`: add two surfaces with point merging and triangle clean-up (`-mergeRegions`, `-points`, `-scale`), matching OpenFOAM v1912 including its messages.
- `vela surfaceCheck`: OpenFOAM's surfaceCheck utility (`-blockMesh`, `-splitNonManifold`, `-outputThreshold`), with OpenFOAM v1912's report, face-label files, zoning `.vtp` and part OBJ files.
- `vela surfaceClean` collapses short edges and sliver triangles of a surface, matching OpenFOAM v1912's surfaceClean.
- `vela surfaceCoarsen`: OpenFOAM's surfaceCoarsen (progressive-mesh vertex reduction), matching v1912's log and written surfaces.
- `vela surfaceConvert`: converts triangulated surfaces between OBJ, STL, binary STL and VTK as OpenFOAM v1912 does (`-group`, `-scale`, `-precision`).
- `surfaceDisplacement` mesh-motion point condition (fixedNormal projection onto an STL surface, clipped to deltaT*velocity): the SnakeRiverCanyon moveDynamicMesh tutorial runs, and matches OpenFOAM v1912 once its motion solve is well conditioned.
- `vela surfaceFeatureConvert`: convert feature-edge files between .eMesh, .obj and .vtk with optional scaling, matching OpenFOAM v1912.
- Parcels landing on surface films in `reactingParcelFoam` (`surfaceFilmModel thermoSurfaceFilm`: absorb, bounce, or `splashBai` splashing into new parcels); validated on the splashPanel tutorial.
- Surface film injection models `curvatureSeparation` and `drippingInjection`
  (the v1912 hotBoxes tutorial's): the film's separated and dripping mass
  becomes cloud parcels through `thermoSurfaceFilm`, with the injected-mass
  totals in the log and the film's OutputProperties. Validated against
  v1912 on the splashPanel tutorial (about 1e-10).
- Surface films (kinematicSingleLayer, thermoSingleLayer with evaporation) run in decomposed (`-parallel`) cases, with the film region decomposed on its own (`decomposePar -region wallFilmRegion`, any split): the film is coupled to gas faces on other processors, its contact angle force crosses processor faces as OpenFOAM v1912 does, and its summaries are reduced over the processors. New parallel gate cases filmPanel and filmEvap.
- The contact angle force of a film accepts a `fixedValue` angle distribution.
- `vela surfaceHookUp`: OpenFOAM's surfaceHookUp (stitch surfaces along close open edges), matching v1912's log and written surfaces.
- `vela surfaceInertia`: OpenFOAM's surfaceInertia utility (solid or `-shellProperties`, `-density`, `-referencePoint`), with OpenFOAM v1912's printed digits and `axes.obj`.
- `vela surfaceInflate`: OpenFOAM's surfaceInflate (inflate a surface along its point normals, backing off where it would intersect), matching v1912's log and written surfaces.
- `vela surfaceLambdaMuSmooth`: lambda/mu (Taubin) and laplacian surface smoothing with optional fixed feature points, matching OpenFOAM v1912.
- `vela surfaceMeshConvert`: polygon surface conversion with `-scaleIn`, `-scaleOut` and `-tri`, matching OpenFOAM v1912.
- `vela surfaceMeshExtract <output>` writes boundary patches and faceZones as an OBJ or STL surface, matching OpenFOAM v1912's surfaceMeshExtract log and file.
- `vela surfaceMeshImport` and `vela surfaceMeshExport` move OBJ/STL surfaces into and out of `<time>/surfaces/<name>/surfMesh`, matching OpenFOAM v1912's log and files (including the export dropping the zones).
- `vela surfaceMeshInfo`: points, faces and area of an OBJ or STL surface (`-areas`, `-xml`, `-scale`), matching OpenFOAM v1912.
- `vela surfaceOrient`: orient surface triangles consistently with a point outside or inside (`-inside`, `-scale`), matching OpenFOAM v1912 (`-usePierceTest` refused).
- `vela surfacePatch` splits surface regions into patches at feature edges (autoPatch), matching OpenFOAM v1912's surfacePatch.
- `vela surfacePointMerge`, `vela surfaceSplitByPatch` and `vela surfaceFind`, matching OpenFOAM v1912 (logs and every file written).
- `vela surfaceRedistributePar <surface> follow|frozen -parallel`: OpenFOAM's surfaceRedistributePar on a decomposed case (no MPI needed), matching v1912's log and the surface and dictionary of every processor.
- `vela surfaceSplitByTopology`: split baffle parts and multiply connected parts off a surface, matching OpenFOAM v1912 file names and log.
- `vela surfaceSplitNonManifolds`: OpenFOAM's surfaceSplitNonManifolds (split edges with four faces by duplicating points), matching v1912's log and written surfaces.
- `vela surfaceSubset`: pick surface faces by points, edges, box, plane and face labels from a surfaceSubsetDict, matching OpenFOAM v1912 (`surface` entry refused).
- `vela surfaceToPatch` gives boundary faces the patch of the nearest surface region, matching OpenFOAM v1912's surfaceToPatch, including on the flange snappyHexMesh tutorial.
- `surfaces` function objects skip a surface with `enabled false` and take a function-object-level `store` as every surface's default, as OpenFOAM v1912 (windAroundBuildings' `planes`).
- OpenFOAM gates for the `rhoCentralFoam/wedge15Ma5` tutorial (gate `rhoCentral`) and the restarted `XiFoam/RAS/moriyoshiHomogeneousPart2` case (gate `xi`).
- chemFoam runs `chemistryType { method TDAC; }` (v1912 TDACChemistryModel) with DAC mechanism reduction (fixed `initialSet`, `automaticSIS off`), writing only the species the reduction has used and `TabulationResults`, as v1912: the ic8h18_TDAC tutorial runs and matches v1912. ISAT tabulation and TDAC in the flow solvers are refused for now.
- reactingFoam (and the other species solvers sharing its species equations) runs TDAC chemistry with DAC mechanism reduction as v1912 does: species start inactive without a field file, are solved and written once a cell's reduction uses them, and `TabulationResults` is written. New gate case counterFlowFlame2D_GRI_TDAC (1e-12 against v1912).
- `vela temporalInterpolate` writes vol and surface fields at times between the saved ones (linear or spline weights), matching OpenFOAM v1912's temporalInterpolate file for file.
- `compressible::thermalBaffle1D<hPowerSolidThermoPhysics>`: 1-D thermal baffles whose solid conductivity follows `kappa0 (T/Tref)^n0` at the mean face temperature. Validated against OpenFOAM v1912 buoyantSimpleFoam on circuitBoardCooling.
- `thermoCoupleProbes` accepts `interpolationScheme cellPoint` (the `thermocoupleTestCase` tutorial's setting): the fluid temperature, speed, density, conductivity, viscosity, Cp and radiation field at each bead are interpolated as OpenFOAM v1912 does.
- `timeVaryingMappedFixedValue` boundary condition (scalars and vectors):
  `constant/boundaryData` samples mapped to the faces with v1912's
  `planarInterpolation` (same jitter and Delaunay triangulation) or
  `nearest`, interpolated in time, with `setAverage` and `offset`. Runs
  `simpleFoam/pitzDailyExptInlet`; new gate `mappedInlet`.
- `vela foamToEnsight` and `vela foamDataToFluent` now write vector and tensor values on symmetryPlane, symmetry, slip and wedge patches (transformed as OpenFOAM evaluates them) instead of refusing.
- `vela foamToEnsight`, `foamToEnsightParts` and `foamDataToFluent` export parallel cyclic patches (values interpolated with OpenFOAM's cyclic weights) and print OpenFOAM's warnings for files without a FoamFile header.
- The same exporters evaluate fixedGradient values, flowRateInletVelocity inlets without a value, and patch types that controlDict libraries define, as OpenFOAM does.
- `surfaces` samples triangulated STL/OBJ surfaces (`sampledTriSurfaceMesh`, `source cells` or `insideCells`) with OpenFOAM v1912's cell choice, `fluxSummary` accepts `mode functionObjectSurface`, and `fieldAverage` averages on stored surfaces (`subRegion`): the `rhoSimpleFoam/gasMixing/injectorPipe` tutorial's function objects now run.
- Boundary condition `turbulentDFSEMInlet` (synthetic eddy method), drawing
  the same eddies as OpenFOAM v1912 so inlet values match to round-off;
  `R`, `L` and `U` from the condition or from `constant/boundaryData`
  (nearest point).
- Boundary condition `turbulentDigitalFilterInlet` (digital-filter and
  forward-stepwise variants), matching OpenFOAM v1912's random inflow,
  including `isContinuous` restarts.
- Validation gate for the simpleFoam turbulentFlatPlate tutorial (kOmegaSST and kEpsilon on its level-3 mesh, with yPlus and wallShearStress) against OpenFOAM v1912.
- The `turbulentInlet` boundary condition (scalars and vectors): random fluctuations around `referenceField`, relaxed in time by `alpha`, drawn from OpenFOAM v1912's random stream so the pisoFoam and rhoPimpleFoam LES pitzDaily tutorials run and match v1912 to round-off.
- Validation gates cover two more v1912 tutorials: cavitatingFoam LES throttle3D (3-D mesh, 2 cells deep and refined once) and icoUncoupledKinematicParcelFoam hopperEmptying (the settled hopper cloud mapped onto the opened hopper, every parcel after 100 steps to 1e-9).
- Gate cases for tutorials that a three-step sweep against v1912 found matching but no gate covered: rhoCentralFoam biconic25-55Run35 (its datToFoam/collapseEdges wedge mesh), sonicFoam RAS nacaAirfoil (star4ToFoam mesh, LaunderSharmaKE), the rhoSimpleFoam and rhoPimpleFoam aerofoilNACA0012 tutorials, and reactingFoam chokedNozzle.
- Incompressible solvers write `nu` at write times for non-Newtonian viscosity models, as OpenFOAM v1912 does (TJunctionArrheniusBirdCarreauTransport tutorial now gated).
- boundaryFoam prints v1912's per-step near-wall line (`Rey`, `uTau`, `nut+`, `y+`, `u+`, `k+`, `epsilon+`), which the boundaryWallFunctionsProfile tutorial reads; that tutorial is now gated at three Reynolds numbers.
- energySpectrum bins modes exactly as OpenFOAM v1912 for any box size (cell-centre IJK gather, shifted FFT slots, v1912's floating-point tie rounding); the decayIsoTurb tutorial's spectrum now matches.
- interIsoFoam gate adds the weirOverflow tutorial (kEpsilon, 5 steps, 1e-14 with the v1912 aliasing emulation).
- Convection schemes `QUICK`, `SFCD`, `SuperBee`, `UMIST` (scalar, `V` and `magSqr`-limited vector forms) and `midPoint`, as in OpenFOAM v1912; the divergenceExample tutorial now runs with all 14 of its schemes.
- Validation gate `tutorialVariants`: the icoFoam cavity family as its Allrun chains it (cavityFine, cavityGrade, cavityHighRe, cavityClipped), cavityMappingTest, elbow, pisoFoam porousBlockage, every divergenceExample scheme and the damBreak fine-mesh variants (interFoam laminar/RAS, multiphaseInterFoam, multiphaseEulerFoam) and the 3-D / 3-DoF sloshing tanks against OpenFOAM v1912.
- The adjoint gate also runs the naca0012 laminar lift objective and seven more v1912 adjoint tutorials as they stand (sbend highRe and lowRe singlePoint sensitivity maps, naca0012 liftMinimumSetup, sbend turbulent primalAdjoint, the steepest-descent and op2 BFGS optimisation loops); the fireFoam gate adds smallPoolFire3D.
- twoPhaseEulerFoam cases run with the `CrankNicolson` ddt scheme (laminar
  phases), matching OpenFOAM v1912 to round-off on the bubbleColumn tutorial,
  including v1912's per-use advance of each `ddt0(...)` field and its alpha
  sub-cycle resetting `alpha.<phase>`'s old-old level. Restarts read and
  write the `ddt0(...)`, `alpha.<phase>_0`, `U.<phase>_0`, `p_rgh_0` and
  `p_0` files, in both directions with OpenFOAM.
- `uncoupledKinematicParcelFoam`: a kinematic particle cloud moved through a frozen compressible flow (`hePsiThermo`:
  `rho = psi p` and `thermo:mu`), with `stochasticDispersionRAS` from kEpsilon-family or kOmegaSST fields. Matches
  OpenFOAM v1912 bit for bit (`tests/lagrangian/uncoupled_kinematic_validation.sh`).
- OpenFOAM v1912 `liquidThermo` (`heRhoThermo`, `pureMixture`, `properties liquid`, `mixture { H2O; }`) in rhoSimpleFoam and rhoPimpleFoam, with v1912's energy (`h = h(T)`, `e = h - p/rho`): the squareBendLiq tutorials and externalCoupledSquareBendLiq now run, and match v1912.
- OpenFOAM v2412 forms seen in its tutorials: `cosine` Function1 and `period` for `sine`/`square`/`cosine`; `setFlow` `vortex2D` with v2412's face flux; fvSolution `norm default|L1_scaled` and GAMG `updateInterval`; `maxAlphaCo` in interCondensatingEvaporatingFoam; `fusedGauss` schemes (run as `Gauss`) and the `fusedFiniteVolume` library.
- Vector jump cyclics: `fixedJump` and `uniformJump` on vector fields, and the `swirlFanVelocity` fan swirl condition, validated against OpenFOAM v1912 on TJunction with a swirling fan (gate `TJunctionSwirlFan`).
- `velocityFilmShell` (OpenFOAM v2412): a wall patch carrying a `kinematicThinFilm` on a finite-area mesh (inclinedPlaneFilm, filmPanel0 tutorials), with the v2412 wall-friction models, gas friction and `dynamicContactAngle` force. Matches v2412 to round-off (gate `filmShell`).
- `makeFaMesh` reads and writes the v2412 `finite-area/` layout (`system/finite-area/faMeshDefinition`, `constant/finite-area/faMesh`); finite-area `limited` lnGrad schemes.
- `#eval` accepts vectors (`vector(x,y,z)`, `+`, `-`, scalar products, `&`, `^`, `mag`, `magSqr`), as v2412 tutorials use them.
- Function objects in the VOF solvers (interFoam family, multiphaseInterFoam,
  driftFluxFoam, ...) can use the mass flux `rhoPhi`, as in the v1912
  waterChannel tutorial (`surfaceFieldValue` on patches and face zones).
  Validated by `tests/multiphase/vof_function_objects_openfoam_validation.sh`.
- fvOption `VoFSolidificationMeltingSource` in compressibleInterFilmFoam (solid fraction of the first
  phase, its momentum sink and latent heat), validated against OpenFOAM v1912.
- The v1912 `pimpleFoam/LES/vortexShed` tutorial runs unchanged with `-strict` and matches v1912 (fields, forces, patchProbes, Curle and the EnSight cutting plane); new gate `vortexShed`.
- `vtkWrite` writes polyhedral cells (VTK face streams, as OpenFOAM v1912), so snappyHexMesh meshes such as the windAroundBuildings tutorial's no longer stop it.
- `vtkWrite` `selection` (cell subsets by topoSet sources with use/add/subtract/subset/invert actions), identical to OpenFOAM v1912's output; it was silently ignored before (windAroundBuildings tutorial).
- Validation gates: simpleFoam `windAroundBuildings` and `motorBike` (serial, potentialFoam start), each on a coarsened snappyHexMesh mesh for 3 iterations, match OpenFOAM v1912 to ~1e-9 or better.
- `vela zipUpMesh`: close cells with hanging vertices (`-region`), matching OpenFOAM v1912 cycle by cycle.

### Changed

- CI: the required "OpenFOAM case compatibility" check now also waits on the adjointOptimisationFoam, particle collision and DPMFoam/MPPICFoam validation jobs, so a failing gate in any of them blocks a merge. `run_gates.py --check` fails when a gate job is left out.
- `solverSelection auto` (the default) now also runs PCG entries with a GAMG preconditioner on systems of at least 500000 cells (`VELA_AUTO_PCG_GAMG_MIN_CELLS`, 0 turns it off). On an A100, buoyantPimpleFoam hotRoom at 1M cells runs 2.4x faster per step and interFoam damBreak at 1M 1.3x faster. Smaller systems and `solverSelection exact` keep OpenFOAM's preconditioner.
- CI: the particle collision gate compares ensembles (three VelaCFD runs
  against seven OpenFOAM runs, each with the particle density perturbed by
  up to 3e-9) within 4 standard errors, instead of one VelaCFD run against
  bands from two perturbed OpenFOAM runs; one run of this chaotic case can
  land in the tail of the spread. OpenFOAM's results are pinned (recorded
  on main, kept until the gate script or OpenFOAM changes).
- Foundation (OpenFOAM 11+) cases use OpenFOAM 13's Avogadro number
  (6.02214e23) for gas constants, as OpenFOAM 13 does; results differ from
  v1912's by about 3e-7.
- OpenFOAM 13 (Foundation) compressible cases now use OpenFOAM 13's viscous stress form and internal-energy pressure work `div(phi, p/rho)`, so a laminar `fluid` case matches OpenFOAM 13 to round-off (it differed by about 1e-3); `VELA_V1912_FORMS` keeps v1912's forms.
- OpenFOAM 13 compressible cases also use OpenFOAM 13's kEpsilon and kOmegaSST forms, its alphat timing, and Prt 1 when there is no `thermophysicalTransport` file, matching OpenFOAM 13 on a turbulent `fluid` cavity (gate `foundationFluidRAS`).
- OpenFOAM 13 (Foundation) incompressible cases with RAS turbulence now
  follow OpenFOAM 13 rather than v1912: its viscous-stress form, kEpsilon's
  epsilon source and bound, kOmegaSST's omega bounds and nut, the epsilon
  and omega wall functions (laminar/log-law by yPlus, no blending by
  default, area-weighted wall cells), the corrected meshWave wall distance,
  `nutMaxCoeff`, and its face-centre formula. pitzDailySteady matches
  OpenFOAM 13 to 1e-11 with kEpsilon and kOmegaSST (it differed by 1e-2 to
  1e-1); gate `foundationRAS`.
- Foundation `semiImplicitSource` fvModels treat the implicit coefficient as
  OpenFOAM 13 does (a sink implicit, a growth explicit; v1912 the reverse).
  The newerFormats gate's Foundation case is now checked against stored
  OpenFOAM 13 results.
- Decomposed k-epsilon runs with an `epsilonWallFunction` now keep epsilon's processor values from its last solve during the epsilon equation, as OpenFOAM v1912 does, so they follow OpenFOAM's `-parallel` runs instead of its serial run (pitzDaily: 1e-3 → 2e-9); `VELA_PROCESSOR_V1912=0` keeps the fresh values.
- Clouds with post-processing `cloudFunctions` (`patchPostProcessing`, `particleTracks`, `facePostProcessing`, `particleCollector`, `particleErosion`, `voidFraction`, `patchCollisionDensity`) now run, with each function reported as ignored (its output is not written yet); `particleTrap` and `particleCollector` with `removeCollected` are still refused.
- CI: the OpenFOAM result cache leaves the logs of earlier steps (`log.blockMesh` and the like, which hold dates and process ids) and the date line of OBJ files out of its key. Nearly every OpenFOAM run in the validation gates missed the cache on pull requests because of them; a repeated gate now replays all its OpenFOAM runs. CI no longer runs for pull requests into the `website` branch.
- `vela polyHexcoreMesh` grows prism layers from the surface by default (`layerControls { layerMethod surface; }` with cut cells): the core is meshed against an offset surface and the layers fill the gap back to the real one. Three layers on motorBike now run stably in OpenFOAM simpleFoam and velaSimple (58% of the wall faces layered); the sphere is fully layered (was 61%). `layerMethod cells` keeps the old behaviour. New `layerControls` keys `featureAngle`, `maxGapFraction`, `nSmoothNormals`, `maxSlope`.
- Decomposed k-omega SST runs now reproduce OpenFOAM v1912's decomposed forms on processor faces (F1 from the face's wall distance, omega's patch values from the last solve), so they follow OpenFOAM's `-parallel` runs instead of its serial run; `VELA_SST_PROCESSOR_V1912=0` keeps the serial forms.
- `VELA_EMULATE_V1912_ALIASING` (validation only) now also repeats the Debian v1912 build's defective product in the `wallShearStress` function object.

### Fixed

- Volumetric B-spline boxes map mesh points to parametric coordinates as OpenFOAM does: Newton overshoots are clipped to 1e-7 and 0.999999 (not 0 and 1), and the volume and its Jacobian are evaluated in OpenFOAM's product order, so mesh points on a face of a morphing box are kept or dropped exactly as OpenFOAM decides.
- adjointOptimisationFoam now takes each primal and adjoint solver's SIMPLE controls (`consistent`, `momentumPredictor`, `nNonOrthogonalCorrectors`) from that solver's `solutionControls` in `optimisationDict`, as OpenFOAM does, instead of from `fvSolution`'s SIMPLE dictionary.
- `writeFormat binary` no longer compresses written files (OpenFOAM turns compression off for binary output); v2412 adjoint uniform files are written in binary when asked.
- v1912 adjoint shape-optimisation cases again sum volumetric B-spline basis products in v1912's order (the v2412 order had moved v1912 results by about 2e-9).
- `advective`/`waveTransmissive` conditions: before their first update in the time loop their snGrad is zero (OpenFOAM's constructor coefficients), as seen by an explicit Laplacian of the first step.
- Compressible and buoyant solvers no longer overwrite a plain `fixedValue` (or other fixed-value) `alphat` patch, such as an inlet, with `rho*nut/Prt` after each turbulence correction: OpenFOAM's fixed-value patches ignore that assignment, so the file's value stays. With a turbulent inlet this changed the energy diffusion in the first cells and gave errors of about 1e-3 against OpenFOAM v1912 from the second time step on.
- cyclicAMI weights now follow OpenFOAM v1912's own face-area-weight algorithm: the advancing-front walk over the target faces (seeds, edge-neighbour order, the 89-degree rule), the restart of poorly covered source faces, and the face-area intersection on v1912's face triangulation. On snapped meshes (pimpleFoam/RAS/propeller) both sides' weights now agree face by face with v1912. Before, overlaps across sharp patch edges were double counted and the propeller's weights were off.
- The rotatingFanInRoom tutorial (fan zone rotating inside a snapped room, cyclicAMI) matches OpenFOAM v1912 to about 1e-11 and is in the propellerAMI gate.
- Refining a strongly distorted (snapped) hex cell no longer reverses its new faces: the anchor order is checked by the cell's signed volume.
- `vela autoPatch` now handles meshes with cyclic and cyclicAMI patches (their faces move to the auto patches, as in OpenFOAM).
- GPU benchmark: SPUMA is now built for a portable CPU target (`-tp=haswell`, `SPUMA_TP` to change it). A build on an Intel Granite Rapids runner made every SPUMA run on an AMD GPU pod die with an illegal instruction.
- Binary-format meshes write `boundary` with a `format binary` header, as OpenFOAM v1912 does, so OpenFOAM can read the binary mappedWall `offsets` lists in it.
- `vela blockMesh` computes block points in OpenFOAM's order (normalised edge weights, sum / 3, vertices as given), so points are bit-identical to v1912's; `table` Function1 values interpolate with OpenFOAM's weights.
- The buoyant solvers' pressure equation now takes `ddt(p_rgh)`'s own `ddtSchemes` entry (it used `ddt(p)`'s, which only differed when a case set them apart).
- `<case>/...` CHEMKIN file names (`CHEMKINFile`, `CHEMKINThermoFile`, `CHEMKINTransportFile`, as in the
  aachenBomb tutorial) now resolve when the case is given as a relative directory (`vela -case .`).
- Two-phase Euler: `mixtureKEpsilon`'s bubble-induced turbulence uses the configured drag model's CdRe instead of always Schiller-Naumann.
- Function1 file paths (`csvFile`, `tableFile`) in region dictionaries (`constant/<region>/...`) resolve from the case directory.
- Cloud logs with no injection models print the empty `Injector :` block once, as OpenFOAM v1912 does (it was printed twice).
- Restarting a cloud from a time with no parcels (a steady cloud, or a transient cloud whose parcels have
  all left) now reads the cloud's output properties (injection state, particle count, collector totals)
  as OpenFOAM does.
- Reacting multiphase parcels write each component's mass fraction of the
  whole parcel (`YH2O(l)` and the like), as OpenFOAM, and read it back so
  on restart; they wrote the fraction within the phase.
- `fixedTemperatureConstraint` and `limitTemperature` take the enthalpy
  of each cell's mixture with multi-component thermo, not the first
  specie's.
- An fvOption outside its time window is no longer reported as unused.
- Decomposed runs: `cellSet` and geometric fvOptions selections now read each processor's own sets and fields instead of the undecomposed case's.
- Decomposed runs: P1 radiation with clouds uses v1912's processor-face value of gammaRad (the cloud absorption has zero values on processor patches).
- Decomposed cloud summaries: average particles per parcel, temperature min/max and the sub-model transferred masses are reduced over all processors.
- Decomposed runs with `pairCollision` no longer stop when the processors need different numbers of move-collide sub-cycles: all of them take the largest count, as v1912 does (its pair and wall models reduce the count with max).
- Pair collisions meet their partners in v1912's order (the cells near each cell in the order of v1912's octree search), so the collision records are listed as OpenFOAM lists them, also on processors whose cell numbers wrap the search's hash table.
- The referred-parcel cloud of `pairCollision` writes its `uniform/lagrangian/referredParticleCloud/cloudProperties`, as v1912 does.
- `vela combinePatchFaces` now handles meshes with cyclic and cyclicAMI patches (their faces are never combined) and writes patch entries in OpenFOAM's full form.
- Reading a field whose constraint condition (`wedge`, `empty`, `symmetry`, `symmetryPlane`, the `cyclic`, `cyclicAMI`, `cyclicACMI` and `processor` families) sits on a mesh patch of another type now stops, as OpenFOAM v1912 does, instead of carrying on (`transformPoints` swept over 140 tutorials: 124 identical, 0 differ).
- compressibleMultiphaseInterFoam corrupted memory on meshes with coupled patches (cyclic, cyclicAMI,
  processor): the mixture density dropped its ghost cells. The dynamicLagrangian LES model's filtered
  velocity had the same fault.
- `vela createBaffles` writes mappedWall/mappedPatch baffle pairs as OpenFOAM v1912 does (`coupleGroup`, `sameGroup off` groups, no offset entries when collocated) and refuses patch types that controlDict `libs` turn into real classes.
- `vela createPatch` ends its log as OpenFOAM does and reads dictionaries that include `<case>/...` files; `vela foamHelp` reads such controlDicts too.
- cuttingPlane surfaces through mesh points on the plane (a plane along a mesh layer): cut points closer than 1e-6 of the mesh bounding box are merged and the collapsed triangles dropped, as in OpenFOAM v1912, instead of writing degenerate triangles on both sides.
- `vela decomposePar` (and the other utilities that read fields as OpenFOAM does) evaluates `cyclicAMI`/`cyclicPeriodicAMI` patches written without a `value` when the field is zero around them, as v1912 does; nonzero fields stay refused because the AMI weights round differently.
- `vela decomposePar` and `vela reconstructPar` write fields the way v1912 does in more cases: extra top-level entries (such as `#include`d values) are dropped, `oriented` is kept; library patch types without controlDict `libs` keep their uniform entries on processors without faces; patch types a controlDict library defines (wall functions, `overset`, `freeSurface*`, radiation) are written in their real form or refused; point fields follow v1912's generic, constraint and `uniformFixedValue` rules; `startFrom firstTime/latestTime` picks the time; rotational cyclics are decomposed (processorCyclic patches carry the cyclic's transform type).
- `vela transformPoints` and other field rewriters evaluate time-varying boundary entries at the field's own time and drop the tokens v1912 ignores after a `uniform` value (missing `;`).
- `flowRateInletVelocity` without a `value` (volumetric, or mass flow with `rhoInlet`) is evaluated from the face areas as v1912's constructor does when `vela decomposePar` and other field rewriters read it; `#include "<constant>/..."` in decomposed field files resolves.
- `fixedNormalInletOutletVelocity` is written with its nested `normalVelocity` patch field in v1912's form (uniform values; nonuniform ones are refused).
- `exprFixedValue` patches are written in v1912's form (value, `valueExpr`, `variables`) instead of being refused.
- `vela decomposePar` and `vela redistributePar` now decompose fields with time-varying Function1 boundary entries (table, csvFile, sine, square, polynomial, scale, ramps) as OpenFOAM v1912 does, with the value evaluated at the field's time; `gamma` of total-pressure patches is 1 unless `psi` is set; csvFile accepts `<constant>/` and `<system>/` file names.
- `vela redistributePar` and `vela reconstructPar` reproduce v1912's zeroed constant `uniformValue` of `uniformFixedValue` patches (read as Zero on a patch without faces: every processor but the master, the reconstructed field, or processor0 without faces); `fanPressure` values stay in place on processor patches.
- `vela redistributePar` drops `tangentialVelocity` of `pressureInletOutletVelocity` where v1912 does (fields built on processors without faces), keeps `patchType` after `type` in decomposed fields, and refuses AMI patch values (interpolated across the AMI by OpenFOAM).
- `vela decomposePar` writes finiteVolume patch types in OpenFOAM's written form, skips backup files but decomposes `.orig` fields, breaks geometric ties with OpenFOAM's exact rotation tensor, and writes empty binary patch lists as `nonuniform 0`.
- Case dictionaries: nested variable names (`${_${FOAM_EXECUTABLE}};`) are expanded, `FOAM_EXECUTABLE` is set to the OpenFOAM application name as OpenFOAM does, and an undefined `$name;` at keyword position is ignored like in OpenFOAM.
- dynamicKEqn: the test filter of U now updates U's boundary conditions, as OpenFOAM v1912's LES filters do (including once while the model is set up), so time-dependent inlet conditions see the same number of updates.
- OpenFOAM could not restart an Euler-Euler case from VelaCFD's output: the
  phase fluxes `phi.<phase>` were written without `oriented` (v1912 then
  stops) and with `calculated` patches where the phase model has
  `fixedValue` ones (v1912 reads the types back and its velocity-consistent
  boundary fluxes then drift). Both now match OpenFOAM's files.
- The notice that a Crank-Nicolson restart starts with an Euler step is
  gone: the solvers with Crank-Nicolson read the `ddt0(...)` fields.
- Euler solvers (twoPhaseEulerFoam, multiphaseEulerFoam, reactingTwoPhaseEulerFoam,
  reactingMultiphaseEulerFoam; pU and faceMomentum): the H/HbyA face values on
  symmetry and symmetryPlane patches are now mirrored as in OpenFOAM, so no flux
  passes through them (they used the cell values). Ported from the
  chtMultiRegionTwoPhaseEulerFoam work; new gates bubbleColumnSymmetry(Face).
- externalCoupled in multi-region runs: a stop asked for in the lock file (`writeNow`, `noWriteNow`, `nextWrite`) now takes effect after the next time step, as OpenFOAM's `Time::stopAt` (the run used to stop at once), and the patch geometry is written only when neither `patchPoints` nor `patchFaces` exists. The OpenFOAM core libraries (`OpenFOAM`, `finiteVolume`) in controlDict `libs` are accepted quietly.
- Multi-region `externalCoupled`: the regular exchange follows OpenFOAM's rule on the time index (`calcFrequency` steps after the last exchange, including exchanges fired by `energyCoupling`).
- The surface film's `<region>OutputProperties` ends like OpenFOAM v1912's (two blank lines before the footer, not four).
- reactingParcelFoam applies fvOptions sources of `rho` (rhoEqn and pEqn); `rebound` patch interactions without `e`/`mu` default to 1 and 0; fvOptions point selections pick OpenFOAM's cell for points on shared faces or vertices (the lowest-numbered cell holding the point).
- `vela foamFormatConvert` no longer refuses fields with `#include`/`#includeEtc`/`#remove` lines or `$var;` entries: like OpenFOAM v1912 (function entries disabled) it keeps them unexpanded, writing each directive line back verbatim and each `$var;` as a quoted keyword; binary-header files with ASCII bodies included. All 138 blockMesh tutorials now convert identically.
- `vela foamFormatConvert` prints OpenFOAM's warnings for files without a header, and the binary-compression warning gives the controlDict line span as OpenFOAM does (included files keep their own line numbers).
- `forces` in interFoam and the compressible solvers ignore `rhoInf` when `rho` names a field, as v1912 does, so `-strict` runs the DTCHull tutorial as written.
- OpenFOAM 13 buoyant `solver fluid` cases (fluid/hotRoom): dpdt now starts at zero as in OpenFOAM 13 (the pressure's old time is created by the first `fvc::ddt(p)`), which removes a 6e-4 K temperature gap after 5 steps; hotRoom matches OpenFOAM 13 to round-off (gate `foundationBuoyantFluid`).
- Energy fvOptions (`fixedTemperatureConstraint`, ...) find the energy variable
  in an OpenFOAM Foundation case's `constant/physicalProperties`.
- Compressible OpenFOAM 13 (`solver fluid`) cases with internal energy now
  match OpenFOAM 13 to round-off: effective diffusivity kappa/Cpv + alphat,
  the pressure corrector keeps the continuity-equation density, and the
  turbulence model's laminar viscosity uses the thermo density. The
  fluid/prism tutorial was 2e-3 off in T after one step. New gate
  `foundationPrism`.
- OpenFOAM Foundation cases: `turbulence off` in a RAS model now keeps the model with its initial turbulent viscosity, as OpenFOAM does, instead of running laminar.
- OpenFOAM Foundation cases: hConst and eConst energies default to `Tref` = 298.15 K, and alphat is updated on the first PIMPLE outer iteration only, as OpenFOAM 13.
- `freestreamVelocity`: the normal gradient comes from the mixed coefficients as in OpenFOAM, not from the stored face value (gradients next to a free stream whose value changed since its last evaluation).
- OpenFOAM 13 `freestreamVelocity` blends by the mean of the face and cell velocities.
- A solver dictionary entry such as `"(U|h|k|epsilon)"` is no longer reported unread when an energy solver copy is made from it.
- `turbulence off` in a v1912 RAS model now freezes the model like OpenFOAM v1912 does: nut keeps its value from the initial fields. Before, Vela ran the case laminar, which only matched Foundation cases.
- Function objects: field expressions (mag, components, grad, div, vorticity, Q, enstrophy, CourantNo, PecletNo, ...), writeCellCentres/writeCellVolumes, fieldMinMax ("in cell N"), volFieldValue and sets now log exactly as OpenFOAM v1912.
- streamFunction follows OpenFOAM v1912's point walk (zero face test |phi|^2 < 1e-15, all its points set to 0), so values agree to the last digit instead of to round-off; CourantNo evaluates (0.5 deltaT) sum|phi| / V in OpenFOAM's order and no longer needs the velocity field.
- Fields written with `extrapolatedCalculated` patches (grad, div) now carry the patch `value` entries, as OpenFOAM writes them.
- GAMG: a coarsest-level matrix whose diagonals span many orders of magnitude (a mesh-motion diffusivity of 1/SMALL at a patch) is no longer mistaken for a singular pure-Neumann matrix and shifted; it is inverted with its diagonal scaled instead. The stock SnakeRiverCanyon tutorial's mesh moved tens of metres off before.
- fvSolution `cache { grad(U); }` is honoured as in OpenFOAM v1912: a cached
  gradient is reused while its field is unchanged, including after a
  coefficient update that re-evaluates boundary values
  (`pressureInletOutletVelocity`). DTCHull (kOmegaSST, LTS) now matches v1912
  to round-off; the free-surface gate runs it on a coarse snappy mesh.
- DTCHullMoving (sixDoF hull) is gated on the same coarse mesh (3 steps, 1e-8).
- `-strict` no longer refuses a case because some values of a dictionary brought in by `#include` (such as v1912's `caseSettings`) are unused when others are read through `$variables`; they are reported as quiet notices, like a wholly unused included dictionary.
- interFoam's `CrankNicolson` momentum term now re-evaluates its stored old
  derivative on every outer corrector, as OpenFOAM does (it was advanced once
  per time step, which differed with more than one outer corrector).
- interFoam and the other p_rgh/MULES solvers on cyclicAMI patches now match
  v1912: MULES limits each AMI half with its own cell's factor, and the
  ddtCorr flux correction is left out on AMI faces (the result was off by a
  few percent next to an AMI).
- `interIsoFoam` now runs interFoam's initial flux correction (initCorrectPhi) at the start, as OpenFOAM v1912 does.
- multiphaseInterFoam: a closed domain (no boundary fixing `p_rgh`) now reads `pRefCell`/`pRefValue` and anchors the pressure level, as OpenFOAM does; before, it was left unanchored.
- compressibleInterFoam: a phase's compressibility term is now off where its volume fraction is exactly 0 (OpenFOAM's `pos(0) = 0`); it was on, so the codes differed where an interface first reaches a cell (depthCharge gates now agree to 1e-7 or better at the end instead of 1e-6).
- `libs` entries naming OpenFOAM libraries whose models VelaCFD implements (`overset`, `sampling`, `forces`, `utilityFunctionObjects`, the rigid-body motion libraries, ...) no longer count as ignored settings, so the overset VOF tutorials run under `-strict`.
- Decomposed clouds: parcels moving to another processor now carry their turbulent dispersion and combustion state (`UTurb`, `tTurb`, `canCombust`); the MPPIC summary's volume-fraction extremes and dense parcel count are those of the whole cloud.
- Decomposed clouds write every processor's `particleCount` in `uniform/lagrangian/<cloud>/cloudProperties`, and particleTracks write to the processor directories with the parcels' `origProcId`.
- interFoam local time stepping: the rDeltaT sweep treats two pieces of information from the same origin as equal whatever their values (as OpenFOAM's sweepData), so a face or cell is not re-taken from a second source at its own origin.
- The steady `lumpedPointMotion/building` tutorial runs as written: static-mesh applications (simpleFoam, potentialFoam, icoFoam, ...) no longer refuse a `constant/dynamicMeshDict`, which OpenFOAM does not read for them, and a dictionary only merged into others by `$name;` (such as `"(cellDisplacement)" { $p; ... }`) reports its unread keywords at its own level instead of loudly.
- `vela mergeMeshes` now writes OpenFOAM's full log (master/add case lines, patch names and dicts, zone names, name-clash notes) and follows `startFrom` for its output time.
- Utility logs (subsetMesh, splitMeshRegions, reconstructParMesh, createBaffles, mergeOrSplitBaffles, setAlphaField, surfaceFeatureExtract, extrudeMesh) end with OpenFOAM's blank line after `End`.
- The cell cutter used by `vela snappyHexMesh` directional refinement and `vela refineMesh` now sizes its hash tables as OpenFOAM does (at least 8 buckets), so the order of split faces matches OpenFOAM for small cut loops and cell sets.
- `vela mirrorMesh` refuses a cyclic patch whose halves differ in size after mirroring, where OpenFOAM aborts.
- `mirrorMesh` matches OpenFOAM v1912 on all 128 swept tutorials: points on the mirror plane stay as read (OpenFOAM's plane adjustment writes to a spare slot), the log has "Create time", "Reading mirrorMeshDict", the switch reports, the old-keyword warnings (`basePoint`, `normalVector`) and the full coupled-patch warning (cyclic and processor patches only, not cyclicAMI), and the plane is printed at writePrecision.
- `momentum` function object: sums with the current cell volumes on moving meshes (it kept the start-time volumes), validated against OpenFOAM v1912 on the pimpleFoam movingCone tutorial (gate `cylindricalFO`).
- The `momentum` function object ignores `origin`/`rotation` when `cylindrical` is false, as v1912 does, so `-strict` no longer refuses XiEngineFoam kivaTest.
- `probes` on moving meshes follow OpenFOAM v1912's `fixedLocations`. By
  default (true), the cells holding the points are found again after each
  mesh motion. Before, the start cells were always kept, which is what
  `fixedLocations false` does. `fixedLocations false` no longer stops
  `-strict` runs (the sloshingTank tutorials).
- `surfaces` on moving meshes are cut again on the moved mesh before each
  write, as in v1912. Before, patch surfaces were written at their start
  positions, and planes stayed where they first cut the mesh.
- `triangulate false` on a patch surface no longer raises a notice. False
  is v1912's default, and it is what VelaCFD writes.
- Validated by `tests/functionObjects/moving_sampling_openfoam_validation.sh`.
  The sloshingTank2D3DoF tutorial's wallPressure surface now matches v1912
  to 6e-11.
- Moving meshes: a solid-body motion restarted without `<time>/polyMesh/points` starts from `constant/polyMesh` (as OpenFOAM v1912), not from the motion's points at the start time.
- Moving meshes: the convection coefficients of `symmetry`/`symmetryPlane` patches use the stored boundary value (OpenFOAM's `transformFvPatchField`), which keeps the old face normals until the field is next corrected.
- Pair collisions on moving meshes rebuild their interaction lists on the moved mesh (as OpenFOAM v1912 does whenever the mesh changes).
- Clouds with `cellValueSourceCorrection` on moving meshes use the current cell volumes for the corrected carrier velocity and temperature (they kept the initial volumes).
- A restarted interFoam on a moving mesh now evaluates its `movingWallVelocity` walls at the start as v1912's initial `CorrectPhi` does. Before, the first step's `sixDoFRigidBodyMotion` forces differed from v1912 by about 3e-3 in the floatingObject tutorial.
- Decomposed MPPIC runs with the stochastic isotropy model no longer abort when a processor has no parcels.
- `-strict` no longer reports entries copied in by a `$variable` and then overridden (such as `"(U|k|epsilon)Final" { $U; relTol 0; }`), nor the controls of `solvers/rho` that OpenFOAM's diagonal density solve looks up.
- probes with `fixedLocations false` now sample the cell value whatever the `interpolationScheme`, as
  OpenFOAM v1912 does, instead of being reported as ignored.
- energyTransport fvOptions are switched off by `active false` (v1912's keyword), not by `enabled`.
- `surfaceFieldValue` reads `weightField` for every operation and uses it for `uniformity`, as v1912.
- OpenFOAM 13 PIMPLE controls in Foundation cases: `outerCorrectorResidualControl` ends the outer loop as OpenFOAM 13 does (incompressible and compressible `fluid`), `simpleRho` is read as v1912's `SIMPLErho`, and on the final iteration a missing `<name>Final` relaxation factor falls back to `<name>` (it was unrelaxed). The compressible `fluid` corrector now starts from the relaxed thermodynamic density and resets the density after the pressure solution only with `simpleRho` or when `limitPressure` clipped the pressure, as OpenFOAM 13. The fluid/angledDuct tutorial now matches OpenFOAM 13 (it differed by 1e3 in alphat). Gate `foundationPorousDuct`.
- Species `elements` sub-dictionaries in OpenFOAM 13 thermophysical files count as read (`-strict` refused the GRI and DLR multicomponentFluid tutorials).
- Foundation cases use OpenFOAM 13's SMALL (DBL_EPSILON) in the ddtCorr coupling coefficient, its viscous stress form in incompressibleVoF, and correct the interface after every mesh motion; a fixed-step Foundation VoF case no longer needs `maxAlphaCo`.
- overInterDyMFoam refuses restarts from a time with a nonzero flux instead of running with an initial flux correction that differs from OpenFOAM v1912.
- Fields written on overset meshes give overset patches `type overset` (motion fields: `cellMotion` with `patchType overset`), as OpenFOAM writes them; reconstructPar refused the zeroGradient/calculated entries.
- overInterDyMFoam: the pressure reference value is read collectively, so a decomposed run with a reference cell no longer hangs.
- Decomposed cloud runs no longer crash when parcels cross a processor boundary: the turbulent dispersion (`UTurb`, `tTurb`) and combustion state (`canCombust`) of a parcel now travel with it.
- Decomposed runs wrote some outputs (`fvOptions` state, cloud files,
  registry objects, the fireFoam `0/ph_rgh`, the `hydrostaticPressure`
  function object's fields) into the case root instead of each
  `processor<N>` directory, and read cloud restarts from there.
- Face fields (phi, Uf, meshPhi) on cyclicPeriodicAMI patches are written
  with patch type cyclicAMI, as OpenFOAM v1912 writes them, so OpenFOAM can
  read and reconstruct them.
- PIMPLE solvers now use the `<p>Final` pressure solver settings on the last corrector of every outer iteration, as OpenFOAM v1912 does (pimpleFoam, interFoam family, rhoPimpleFoam, buoyantPimpleFoam, fireFoam, shallowWaterFoam, the Euler and overset solvers); sonicFoam and sonicLiquidFoam keep them for the final outer iteration only, also as v1912.
- Cell-to-point interpolation of vectors (cellPoint sampling, vtkWrite `interpolate`, ensightWrite `nodeValues`, isoAdvector point velocities) applies OpenFOAM's symmetry, symmetryPlane and wedge point constraints, as v1912's volPointInterpolation does.
- Cell-to-point interpolation (isoAdvector, and `cellPoint` in the sets and surfaces function objects) now adds the cells on both sides of translational cyclic patches, as OpenFOAM's volPointInterpolation, instead of using one side only (which was flagged as an approximation).
- Cell-to-point interpolation in decomposed runs adds the coupled
  contributions in OpenFOAM v1912's order (collocated copies, then cyclic
  and processorCyclic sides, then the master copy's value), so points where
  a split cyclic meets a processor boundary get v1912's values.
- `vela polyHexcoreMesh` layers end in steps instead of wedge cells (`mixedFaceLayers`), and cells with new inverted face tets or under 4 faces lose their layers. One layer on motorBike now runs stably in OpenFOAM simpleFoam and velaSimple (48% of the wall faces layered). New `layerControls` keys `maxVolumeRatio`, `minFaceWeight`, `mixedFaceLayers`.
- `vela postProcess` and function objects write `value` on extrapolatedCalculated patches again, as OpenFOAM v1912 does (a merge had dropped it).
- `potentialFoam` zeroes `inletOutlet` (and other mixed) velocity patches at start-up as OpenFOAM's assignment does; only fixed-value patches keep their values.
- The `pressure` function object no longer refuses a `U` entry naming a
  field that does not exist (such as `U UInf`) in the static modes, which
  never read the velocity (v1912 accepts it).
- reactingTwoPhaseEulerFoam/reactingMultiphaseEulerFoam phase change with an
  `isothermal` diameter: the start-up interface temperature now uses d0, as
  OpenFOAM v1912 does, instead of d0 (p0/p)^(1/3). A restart of the
  bubbleColumnEvaporating tutorial was 1e-6 off OpenFOAM's restart; it now
  agrees to ~1e-10 (new `reactingEvaporatingCN` case in the restart gate).
- Euler-Euler solvers: velocity patches derived from `partialSlip` now fix the phase flux and keep their values when the velocity is assigned, as in OpenFOAM (the reconstructed velocity no longer leaks into slip walls).
- `vela redistributePar` handles `writeCompression on` as v1912 does (every file but `boundary` gzipped) and no longer replaces compressed zone files with empty ones.
- `vela redistributePar` writes more library patch types as v1912 does (nutU/nutLowRe/nutUSpalding/nutUBlended/nutkRough wall functions, alphatJayatilleke, turbulentMixingLengthFrequencyInlet, convectiveHeatTransfer, outletMachNumberPressure) and keeps types no loaded library defines (tractionDisplacement, copiedFixedValue) as generic, as read.
- Meshes written by the utilities add a wall or constraint patch's own type to its `inGroups`, as OpenFOAM's patch constructors do.
- `vela redistributePar` also writes `lumpedMassWallTemperature` and evaluates `freeSurfacePressure` without a value (as `pa`), as v1912 does.
- `vela refineMesh` now writes OpenFOAM's log line for line: the mesh edge statistics before and after refinement, the global coordinate system, the controlDict switch reports, and OpenFOAM's set and cellMap paths. It also picks the refinement directions of 1-D meshes as OpenFOAM does, and honours `startFrom latestTime`/`firstTime`.
- `vela renumberMesh` writes OpenFOAM v1912's log (band and profile before and after, the method lines, one "Reading <class>:" line per class, hexRef8 data, header warnings), reads renumberMeshDict only with `-dict` as OpenFOAM does, picks the time as OpenFOAM's time options do (`-time`, `-latestTime`, `-constant`) and supports `-frontWidth`.
- `vela renumberMesh` now matches OpenFOAM v1912 on every blockMesh tutorial it was refused or differed on: cyclic neighbours join the Cuthill-McKee graph, `.orig` fields are renumbered too, `startFrom latestTime`/`firstTime` pick the time directory, controlDict `libs` patch types and `flowRateInletVelocity` without a value get their constructed form, and `uniformFixedValue` point fields (fvMotionSolvers, or generic without it) are written as OpenFOAM writes them.
- Restarts with a `backward` time scheme now match OpenFOAM v1912: pimpleFoam, rhoPimpleFoam, buoyantPimpleFoam and buoyantBoussinesqPimpleFoam read the `<field>_0` and `phi_0` files and the `deltaT0` in `uniform/time`, and write the same `_0` files v1912 writes, so OpenFOAM can restart from VelaCFD's output and the reverse (before, the first step after a restart was ~2% off). A restart without `_0` files uses v1912's backward step with copies of the old levels instead of plain Euler. Gate `restart` (`tests/solvers/restart_validation.sh`).
- buoyantBoussinesqPimpleFoam (and the other `p_rgh` solvers) with `ddtSchemes backward`: the flux `ddtCorr` used Euler weights, which put U ~0.3% off v1912 from the second step.
- Restarts with an adjustable time step now match OpenFOAM v1912: the first step after a restart uses the written `deltaT` as its previous time step (backward `ddt` was up to 8e-3 off before), and `uniform/time` now records the real previous step as `deltaT0`. `chtMultiRegionFoam` restarts now read the written time index and time step too; they restarted from controlDict's `deltaT` and redid the initial time-step adjustment.
- `vela transformPoints -rotate` and `vela surfaceTransformPoints -rotate` build the rotation tensor operation by operation as OpenFOAM does, so rotated binary output is bit-identical.
- Spalart-Allmaras (RAS and DES): grad(nuTilda) and the nuTilda diffusivity now see nuTilda's boundary values after the boundary coefficients are updated, as v1912 does (it builds the equation's right-hand side first). This matters when an inlet's `value` entry differs from what the condition sets, such as timeVaryingMappedFixedValue on the first step (surfaceMountedCube: 0.5% in nuTilda before).
- The `setTimeStep` function object acts at most once per time index, as
  v1912: a solver's Courant-number initial step is no longer replaced on the
  first step.
- kOmegaSST and kOmega update the `omega` boundary coefficients before
  `grad(omega)`, as OpenFOAM: a `turbulentMixingLengthFrequencyInlet` now
  sees the current `k` there.
- `flowRateInletVelocity` keeps the file's `value` until its first update,
  as OpenFOAM (restarts no longer re-evaluate it with `rhoInlet`).
- Steady species equations have no time derivative.
- The reacting parcel solvers log `T gas min/max` over the boundary values
  too, and write no `lagrangian` files for an empty cloud.
- `vela singleCellMesh` prints OpenFOAM's warnings for files without a FoamFile header in its log.
- sixDoFRigidBodyMotion with Crank-Nicolson and rotation constraints: the rotation now matches OpenFOAM v1912 (the initial angular momentum is not constrained, and the rotation is neither constrained again nor damped), where it differed by up to 1e-3.
- Laplacian mesh motion no longer re-evaluates slip point patches before the motion solve; like OpenFOAM v1912 they keep the previous solve's values in the non-orthogonal correction (about 1e-7 on curved slip walls).
- Solid regions of `chtMultiRegionFoam`/`chtMultiRegionSimpleFoam` now read `betavSolid` (it scales the ddt and Laplacian terms, as in OpenFOAM); it was ignored before. The `Min/max T` line includes the patch values, as OpenFOAM's.
- Decomposed engine runs write `logSummary` in each processor directory, as OpenFOAM does, and moving-mesh cloud runs rebuild their point interpolation with the processor boundaries.
- Steady clouds restore a reseeded random generator after each evolve, as OpenFOAM v1912's stored cloud copy does
  (it only mattered for clouds that draw random numbers when built: spray clouds with `patchInjection`).
- Steady clouds wrote their decomposed parcels to the undecomposed case directory.
- Decomposed reacting clouds no longer count a removed parcel's last sub-model masses again.
- Steady (SIMPLE) runs with a `ddtSchemes` other than `steadyState` now keep the time derivative of the turbulence equations and of `scalarTransport`, as OpenFOAM v1912 does (rhoSimpleFoam's injectorPipe tutorial, `default Euler`): k and epsilon matched OpenFOAM only to ~1e-4 after one iteration before, now to ~1e-12. The new `injectorPipe` gate runs the tutorial with its surface function objects against v1912.
- `fvSolution` dictionaries named `relaxationFactors-*` (kept for `$`-merging) and fieldAverage's OpenFOAM 2.x `resetOnStartUp`/`resetOnOutput` switches, which v1912 never reads, are no longer loud unread notices under `-strict`.
- controlDict `stopAt writeNow`, `noWriteNow` and `nextWrite` now end the run as in v1912 (after the first step, writing it for writeNow; at the next write time for nextWrite). Before, the solvers ran to endTime; an invalid stopAt is now an error.
- `-strict`: a dictionary merged elsewhere with `$name;` is no longer
  reported as unread (its unread entries still are).
- Utilities that subset meshes (subsetMesh, splitMeshRegions) read and write empty patch values as OpenFOAM does (`nonuniform 0()`), and keep binary list entries exact.
- `subsetMesh` now writes what OpenFOAM v1912 writes, field files and log included (swept over 150 tutorials: 104 identical, 0 differ, the rest refused or failing in OpenFOAM too). Fields are written as new fields in the form their conditions write (no `#include`d extra entries, controlDict `libs` forms); cyclic faces whose partner cell is dropped go to the exposed-face patch ("Uncoupled N faces"); fields are listed per class; sets are listed ("Reading cellSet: ...") and written in OpenFOAM's hash order; the "mapper does not map all values" warnings, controlDict switch reports and header warnings are printed; `fixedFluxPressure` and `uniformFixedValue` are re-evaluated as OpenFOAM does; generic patch entries that OpenFOAM leaves uninitialised on exposed faces are refused.
- `createPatch` keeps empty patches that the dictionary names, and coupled ones, as OpenFOAM does ("No patches removed.").
- `subsetMesh` subsets point fields (written forms as `renumberMesh` decodes them, values mapped per patch point; an emptied point patch writes empty lists): 15 more tutorials identical. Points new to a patch, which OpenFOAM leaves uninitialised, are refused.
- `vela surfaceFeatureExtract` trims feature lines with v1912's exact walk (from each unassigned feature edge, never starting at a feature point), so open-edge loops are no longer trimmed away (propeller tutorials); its log now prints the surface's vertices and bounding box, the switch words as read, and the initial feature set after trimming with its feature points.
- Time directories are named as OpenFOAM names them when an adjustable time step makes a write time need more digits: `timePrecision` is raised until the name tells the time apart from the previous one (OpenFOAM's "Increased the timePrecision" rule), instead of writing a rounded name.
- `hPolynomial` thermo now reads `Sf` (required by OpenFOAM), and `nMoles` of multi-component species is no longer reported as unread.
- `vela topoSet` and `vela setFields`: source log lines now match OpenFOAM v1912 for zoneToCell/zoneToFace/zoneToPoint (one "Found matching zone" line per zone), fieldToCell (the field range first), labelToFace with subtract and setsToFaceZone (orientation wording).
- `vela topoSet`: setsToFaceZone leaves internal faces with both or neither cell in the cell set unflipped (with OpenFOAM's warning), and faces already in a face zone keep their orientation when added again; setsToFaceZone with subtract is refused.
- `vela transformPoints -rotateFields` writes controlDict-library patch types (wall functions, overset, freeSurface*, ...) in their own v1912 form and evaluates `flowRateInletVelocity`/`cyclicAMI` patches written without a value, instead of refusing them.
- `vela transformPoints` writes OpenFOAM v1912's log: the rotation tensor and its inputs, origin and scaling lines, fields read per class, header warnings, and the absolute points directory.
- Triangulated-surface reading accepts OBJ faces before the first group (region `zone0`) and, for surfaceRefineRedGreen, binary STL facet attributes as regions, and splits OBJ polygons into a fan of triangles as triSurface does; legacy VTK surface output no longer ends a short line with a space.
- A turbulenceProperties dictionary that has both `RASModel` (or `LESModel`, `laminarModel`) and `model` now selects the `RASModel` entry, as OpenFOAM v1912 does.
- Cloud summaries print the `Injector :` block (0 parcels added, 0 mass introduced) when `injectionModels` is empty, as OpenFOAM v1912 does.
- CHEMKIN files named with `<case>`, `<constant>` or `$FOAM_CASE` are no longer prefixed with the dictionary's directory, so chemFoam and sprayFoam tutorials find their mechanisms.
- Function1 table files accept `<constant>` and `<system>` in their names.
- `rhoMin` and `rhoMax` may be dimensioned (`rhoMin [1 -3 0 0 0] 0.5;`) as in OpenFOAM.
- Several mesh and surface utilities (surfaceConvert, transformPoints, deformedGeom, surfaceInertia, surfaceMeshImport, the cell cutter) compile again in single-precision builds.
- `<case>`, `<system>` and `<constant>` include paths now resolve correctly when the case is given as a relative path such as `../a` (for example the added case of `vela mergeMeshes`). `vela mergeMeshes` also reads `<case>` includes in the master case's controlDict.
- `vela collapseEdges` now honours `startFrom latestTime` and `startFrom firstTime`, and reports the controlDict switches as OpenFOAM does.
- `vela orientFaceZone` now prints vectors at the controlDict writePrecision and reports the controlDict switches as OpenFOAM does.
- `vela collapseEdges` now handles meshes with cell, face and point zones. Zones follow the renumbering as in OpenFOAM. A mesh that has an element in two zones of the same kind is still refused.
- About 40 mesh and post-processing utilities now print OpenFOAM's controlDict switch reports after "Create time". This covers `DebugSwitches`, `OptimisationSwitches` and unregistered `compressible::` switches.
- These utilities now start where OpenFOAM's Time does: the `startTime` value itself, even when that directory does not exist, or the first or latest time directory for `startFrom firstTime` or `startFrom latestTime`.
- Fixes found by the new tutorial sweeps:
  - `vela autoPatch` and `vela refinementLevel` print numbers at the controlDict writePrecision.
  - `vela rotateMesh` prints OpenFOAM's warnings for files without a header. It refuses fields on meshes with AMI patches.
- forces/forceCoeffs `writeFields`: `<name>:force` and `<name>:moment` can be sampled by later function objects (probes reported them as not found).
- Curle: the first backward step uses Euler's coefficients while p's old-old value is a copy, and the field appears at the first execute, so probes write `probes/<first step>/Curle` as v1912.
- `PIMPLE/transonic` is no longer reported as unread in incompressible cases.
- The wedge point correction of the Laplacian motion solvers uses OpenFOAM's wedge normal (the plain average of the face unit normals, not normalised again), so moved wedge meshes keep OpenFOAM's points to the last bit.
- sixDoFRigidBodyMotion: the motion scale uses OpenFOAM's point-edge wave distance from the body patches (serial runs), partly moving points follow v1912's unnormalised quaternion power, zero-length linear springs no longer give NaN, and `empty` point patches are accepted, so the wingMotion2D tutorial runs and matches v1912 (new gate).
- Dictionaries: an undefined `$name;` merge entry is skipped, as in v1912 (an undefined value `$name` stays an error).

### Performance

- Adaptive mesh refinement builds each cell's point list once per update as flat arrays (it was built twice, as one vector per cell). damBreakWithObstacle at 258k-458k cells: 15.2 s -> 11.9 s for 4 steps on 4 CPU cores; results unchanged.
- Adaptive mesh refinement builds the faces of the refined mesh on several CPU threads (meshes without cyclic patches); results are unchanged.
- GPU chemistry solves the costliest cells of the last solve (by ODE work) on the CPU cores while the GPU kernel integrates the rest, so a few stiff cells near a flame or a spray no longer set the kernel's time (A100, aachenBomb spray: 117 -> 81 ms per time step). The choice is deterministic. `VELA_CHEM_HOST=0` turns it off; `VELA_CHEM_HOST_REPORT=1` prints the split.
- Warp-per-cell chemistry on the GPU: each cell's ODE integration (reaction
  rates, Jacobian, LU factorisation and solves) is spread over the 32 lanes of
  a warp, with results identical to the one-thread-per-cell integrator. It is
  on by default for mechanisms of 10 or more species
  (`VELA_CHEM_WARP_MIN_SPECIES`); `VELA_CHEM_WARP=0|1` forces it off or on.
  A100, counterFlowFlame2D: GRI-Mech (53 species) 86 -> 43 ms per step, a
  36-species mechanism 51 -> 29, a 10-species hydrogen one 9.8 -> 9.2.
  `VELA_CHEM_WARP=2` also spreads the back substitutions (about 5% faster,
  round-off differences).
- Lagrangian clouds whose parcels must move in order (source correction, dispersion, breakup draws, child parcels, steady coupled clouds, exact thermal/reacting sources) now run that one-thread move on the host CPU over host copies of the arrays it touches, instead of on a single GPU thread. Results are unchanged. `VELA_HOST_SCOPE=0` turns it off on GPU builds; `VELA_HOST_SCOPE_REPORT=1` prints the copied bytes.
- The host copies of those moves reuse page-locked buffers between time steps. `VELA_HOST_SCOPE_REPORT=2` lists every copied array.
- Particle clouds on the GPU copy one status word per parcel move instead of
  the parcels' patch-fate and removal arrays (DPM/MPPIC collision sub-cycles
  move the parcels dozens of times per time step).
- Particle clouds sort their per-cell momentum, energy, mass and void-fraction
  sources with one GPU thread per parcel instead of one per source slot
  (32 per parcel), for every move sub-cycle.
- Colliding clouds (DPMFoam, pairCollision) work out each parcel's position, equivalent size, mass and angular velocity once per collision sub-cycle instead of once per neighbour, and check for collision-record overflow once per time step instead of after every sub-cycle.
- Moving meshes reuse the multicolour ordering of a matrix (and of each GAMG level) when its rows have the same structure as one coloured recently, instead of colouring it again after every move. Results are unchanged.
- Moving meshes compute their geometry (face and cell centres, areas, volumes, swept volumes, interpolation weights, moving-wall velocities) on the GPU, bit for bit the CPU's values, and re-address coupled (AMI) faces without rebuilding the face rows: about 25-30% less mesh-motion time per step on an A100. `VELA_HOST_GEOMETRY=1` keeps the host path; `VELA_CHECK_DEVICE_GEOMETRY=1` compares the two every move.
- Euler solvers: the phase-fraction and temperature log lines take one or two device reductions instead of up to six, so the GPU waits less often per time step; results are unchanged.
- Reacting Euler solvers: the mask of boundary faces that ignore arithmetic updates is uploaded once per patch layout instead of on every alpha and pressure corrector, removing per-step host-to-device copies that split the recorded GPU graphs.
- Hex refinement (`vela refineMesh` hexRef8 path, `vela refineHexMesh`, snappyHexMesh refinement and adaptive refinement) keeps its face and edge lookups in compact flat hash tables and frees its temporaries early: refining a 125k-cell cube to 1M cells now peaks at 592 MB in 9 s (was 1476 MB, 20 s; OpenFOAM v1912 529 MB), and the 1.2M-cell surfaceMountedCube refines to 9.7M cells in 5.8 GB (it ran out of memory at 15 GB before; OpenFOAM 4.9 GB). Results are unchanged.
- The multicolour DIC/DILU preconditioner reads each colour's rows from a sliced ELLPACK copy split into earlier- and later-colour entries, so the forward and backward sweeps make coalesced loads and skip the colour test. On an A100, interFoam damBreak runs 21% faster per step at 20k cells and 32% faster at 1M cells. Results are bit-identical.
- multiphaseInterFoam (and compressibleMultiphaseInterFoam and icoReactingMultiphaseInterFoam) interpolates each phase's fraction and gradient to the faces once per sweep and shares them across the phase pairs, instead of once per pair. damBreak4phase runs 20% faster per step on an A100 (alpha kernels 1742 to 1180 per step). Results are bit-identical.
- multiphaseInterFoam (and compressibleMultiphaseInterFoam, icoReactingMultiphaseInterFoam): each phase's interpolated gradient, face value and snGrad are computed once per sweep instead of once per phase pair in the alpha corrections and the surface-tension force (damBreak4phase: a third fewer alpha kernels, 40% fewer in the pressure assembly); results are bit-identical.
- Overset donor search finds the cell holding a point through a grid of bins instead of scanning every cell of the donor zone, with the same first hit. simpleRotor refined to 100k cells: 21 s -> 1.8 s per time step on 4 CPU cores; results unchanged.
- Lagrangian clouds sort crowded per-cell parcel lists with a heap sort instead of an insertion sort, so dense packings (MPPIC column) no longer spend milliseconds per step in one GPU thread. Results are unchanged.
- GPU: thermo kernels of pure (single-component) mixtures read the thermophysical properties in place instead of copying them into every thread. The copy made every thermo kernel spill (255 registers and over 1 KB of local memory per thread); the pure-mixture kernels now use 50-80 registers and no local memory. Results are unchanged.

## [0.6.0] - 2026-12-14

### Highlights

`vela` now runs 78 of OpenFOAM v1912's 103 solver applications (69 in 0.5.0)
and 79 of its 158 utilities. Every item is checked against OpenFOAM v1912.

- **New solvers:** cavitatingFoam, compressibleInterDyMFoam, XiEngineFoam
  and PDRFoam, overRhoPimpleDyMFoam and overRhoSimpleFoam, rhoCentralDyMFoam
  and sonicDyMFoam; overBuoyantPimpleDyMFoam gains kOmegaSST and realizableKE.
- **Surface films and fire:** kinematic and thermo surface films with
  evaporation and film wall functions in reactingParcelFoam, and
  reactingOneDim pyrolysis regions for fireFoam.
- **Mesh converters:** gmsh, Fluent (2-D and 3-D), ANSYS, KIVA, I-DEAS UNV,
  Netgen, TetGen, Adventure, PLOT3D, GAMBIT, CFX-4, STAR-CD, VTK and
  AVL/FIRE importers; Fluent, STAR-CD and FIRE exporters; polyDualMesh.
- **Other utilities:** setExprFields and setExprBoundaryFields, mapFieldsPar,
  PDRsetFields, boxTurb, applyBoundaryLayer, engineSwirl, the thermophysical
  tools (adiabaticFlameT, equilibriumCO, ...), profilingSummary, noise and
  more.
- **Coded input:** `#codeStream` in dictionaries and the `coded` function
  object, compiled against an OpenFOAM-style interface.
- **Boundary conditions and fvOptions:** atmospheric boundary layer
  conditions, `exprFixedValue`/`exprMixed`, vector jump cyclics and
  swirlFanVelocity, wave generation, humidity-coupled CHT walls,
  effectivenessHeatExchangerSource and directionalPressureGradient.
- **Docs:** a Migrating from OpenFOAM guide and a generated features matrix.
- **Performance:** Lagrangian injection and collision lists stay on the GPU.

### Added

- `vela ansysToFoam` converts ANSYS input meshes (flange tutorial) to the same `constant/polyMesh`, face zones and cell zones as OpenFOAM v1912.
- `vela applyBoundaryLayer` gives the start-time `U` a 1/7th-power boundary-layer profile near walls (`-ybl` or `-Cbl`), identical to OpenFOAM v1912's applyBoundaryLayer (pitzDaily). `-writeTurbulenceFields` is refused.
- Atmospheric boundary layer conditions `atmBoundaryLayerInletVelocity`, `atmBoundaryLayerInletK`, `atmBoundaryLayerInletEpsilon` and the `nutkAtmRoughWallFunction` wall function (simpleFoam turbineSiting tutorial), validated against OpenFOAM v1912.
- `vela boxTurb` fills `U` with divergence-free random turbulence of the `boxTurbDict` spectrum and writes `graphs/<time>/Ek.xy`, identical to OpenFOAM v1912's boxTurb (same random sequence; boxTurb16 tutorial).
- The simpleCarSolarPanel tutorial now runs as shipped (prghTotalPressure roof); its flow is validated against OpenFOAM v1912.
- `cavitatingFoam`: transient cavitation with the homogeneous equilibrium model (barotropic `linear`, `Chung` and `Wallis` compressibility, PIMPLE, laminar/RAS/LES, `maxAcousticCo` time-step control). Validated against OpenFOAM v1912 on its throttle tutorials (RAS and LES, a restart, ~3e-13).
- `vela cfx4ToFoam` converts CFX-4 multi-block geometry files (glued blocks, wall/symmetry/patch types) to the same polyMesh as OpenFOAM v1912.
- Multi-region CHT: the `humidityTemperatureCoupledMixed` wall condition
  (condensation and evaporation of a water film between a fluid and a solid
  region, as the windshieldCondensation tutorial), and `scalarTransport`
  function objects in fluid regions (`region <fluid>`).
- Function objects `cloudInfo`, `dataCloud`, `vtkCloud` and `particleDistribution` for the particle solvers' clouds, with OpenFOAM v1912's parcel `selection` (stride and field filters), matching its output files.
- Function object `icoUncoupledKinematicCloud`: tracks a kinematic particle cloud through the flow of an incompressible solver such as pimpleFoam, matching OpenFOAM v1912.
- Function object `dsmcFields` (UMean, temperatures and pressure from dsmcFoam's averaged fields), and `forces` with `directForceDensity`; dsmcFoam's cloud fields can now be averaged by `fieldAverage`. The dsmcFoam tutorials run with their function objects and match OpenFOAM v1912.
- `#codeStream` in dictionaries: the code is compiled against VelaCFD's OpenFOAM-style coded interface and its output replaces the directive (blockMeshDict vertices and spline edges of the potentialFoam cylinder and bump2D tutorials mesh identically to OpenFOAM's blockMesh).
- `coded` function object: `codeData`, `codeRead`, `codeExecute`, `codeWrite` and `codeEnd` compiled against VelaCFD's OpenFOAM-style interface, with access to the mesh, the fields of the run (`lookupObject`), field writing and `setDeltaT`; validated against OpenFOAM v1912 equivalents.
- Coded function objects: whole-field algebra on volume fields, writable fields of the run (`primitiveFieldRef`, `correctBoundaryConditions`, `write`), `FatalErrorInFunction`, and common OpenFOAM headers in `codeInclude`; the coded function objects of the potentialFoam cylinder and rutlandVortex2D tutorials run unchanged.
- `vela -postProcess -dict <file>` runs the `functions` of another file (e.g. `system/preProcess`).
- `compressibleInterDyMFoam`: compressibleInterFoam on a moving mesh, with
  its own dilatation, alpha sources and pressure equation, CorrectPhi with
  the start-of-step divergence, and the mesh-face velocity Uf, as in
  OpenFOAM v1912. Validated on the `sloshingTank2D` tutorial
  (`tests/multiphase/compressible_dym_openfoam_validation.sh`).
- compressibleInterFoam cases with `simulationType twoPhaseTransport` (a laminar Stokes or Maxwell model per phase, as in the climbingRod tutorial), with `symmTensorPhaseLimitStabilization` (and its scalar and vector forms) and symmTensor fields on wedge patches. Validated against OpenFOAM v1912 on climbingRod.
- `vela datToFoam` writes the wedge points of a 2-D structured `.dat` grid to `constant/points.tmp` byte for byte as OpenFOAM v1912 (biconic25-55Run35 tutorial).
- `directionalPressureGradientExplicitSource` fvOption (the windshield tutorials' air deflector): DarcyForchheimer, constant and volumetricFlowRateTable pressure drops, incompressible and compressible solvers, restart from `uniform/<name>Properties`; matches OpenFOAM v1912 to 1e-11.
- `effectivenessHeatExchangerSource` fvOption for rhoSimpleFoam, rhoPimpleFoam and the other compressible solvers: heat exchanged with a secondary flow from an effectiveness table of the primary mass flux through a face zone, with the optional `targetQdot` control of the secondary inlet temperature. Validated against OpenFOAM v1912 (`rhoHeatExchanger`, `rhoPimpleHeatExchanger` in the fvOptions gate, ~1e-10).
- `vela engineSwirl` sets the start-time `U` to the Bessel-function swirl of `constant/engineGeometry`, identical to OpenFOAM v1912's engineSwirl (kivaTest mesh).
- `exprFixedValue` and `exprMixed` boundary conditions (scalars and vectors): patch expressions of the run's fields, with variables, remote variables (`name{patch}`) and the `setExprBoundaryFields` expression language. Validated against OpenFOAM v1912 on the `TJunctionAverage` tutorial and a laminar channel (new gate `tests/solvers/expr_bc_validation.sh`, ~1e-11).
- Function object `extractEulerianParticles`: parts of a phase crossing a faceZone become particles in the `eulerianParticleCloud` cloud (positions, diameters, velocities, injection times, coarse-face tags) with collected and discarded counters, matching OpenFOAM v1912.
- `vela fireToFoam` converts AVL/FIRE polyhedral meshes (ASCII and binary, cell and face selections) to the same `constant/` files as OpenFOAM v1912.
- `vela fluent3DMeshToFoam` converts 3-D ASCII Fluent meshes of any cell shape (polyhedra included) to the same polyMesh as OpenFOAM v1912, with `-scale`, `-ignoreCellGroups`, `-ignoreFaceGroups` and `-cubit`.
- `vela fluentMeshToFoam` converts ASCII Fluent/TGrid meshes (2-D meshes extruded, `-scale`, `-2D`, `-writeSets`, `-writeZones`) to the same `constant/polyMesh`, sets and zones as OpenFOAM v1912; the elbow tutorial converts identically.
- `vela foamMeshToFluent` writes the mesh as an ASCII Fluent mesh (`fluentInterface/<case>.msh`) byte for byte as OpenFOAM v1912 (elbow tutorial, mixed and polyhedral meshes).
- `vela foamToFireMesh` writes the mesh as an AVL/FIRE polyhedral mesh (ASCII or binary), byte-identical to OpenFOAM v1912.
- `vela foamToStarMesh` writes the mesh as PROSTAR v4 .vrt/.cel/.bnd files, byte-identical to OpenFOAM v1912 (cell tables, boundary regions, polyhedra).
- `vela foamUpgradeCyclics` splits old-style cyclic patches into `_half0`/`_half1` pairs in the mesh and every field, writing the same files as OpenFOAM v1912's foamUpgradeCyclics.
- `vela gambitToFoam` converts GAMBIT neutral files (bricks, wedges, pyramids, tetrahedra, boundary sets) to the same polyMesh as OpenFOAM v1912.
- Boundary conditions `uniformNormalFixedValue`, `fixedProfile`,
  `uniformFixedGradient`, `fixedMeanOutletInlet`, `outletMappedUniformInlet`,
  `matchedFlowRateOutletVelocity`, `inletOutletTotalTemperature` and
  `uniformDensityHydrostaticPressure`, matching OpenFOAM v1912 (gate
  `tests/solvers/general_bc_validation.sh`).
- `vela gmshToFoam` converts Gmsh `.msh` meshes (ASCII formats 1, 2 and 4.1) to `constant/polyMesh` with the same points, faces, patches, zones and sets as OpenFOAM v1912's gmshToFoam, including its inside-out cell correction and `-keepOrientation`; gate `tests/utilities/mesh_conversion_validation.sh`.
- `hydrostaticPressure` function object (v1912 `libinitialisationFunctionObjects`): hydrostatic initialisation of p_rgh, p and rho from `ph_rgh` in the buoyant solvers, compressible and incompressible thermo, `pRef none`/`pInf`, `reInitialise`; validated against v1912 on hotRoom (`tests/functionObjects/hydrostatic_validation.sh`).
- `vela ideasUnvToFoam` converts I-DEAS universal files (tetrahedra, prisms, hexahedra, groups as patches, cellZones and faceZones) to the same polyMesh as OpenFOAM v1912.
- The iglooWithFridges tutorial (snappyHexMesh mesh) is validated against OpenFOAM v1912 in the heat-transfer gate.
- The `scalarTransport` function object in interFoam cases, including its
  two-phase form (`phase`: diffusivity only where the phase fraction is
  above 0.99, the `alphaPhiUn` flux, sources times the phase fraction) and
  its own `fvOptions` sources (in incompressible solvers). Validated with the
  `angledDuct` tutorial's object on damBreak
  (`tests/multiphase/openfoam_validation.sh`).
- `vela kivaToFoam` converts KIVA-3/KIVA-3V grids (kivaTest tutorial) to the same `constant/polyMesh` as OpenFOAM v1912, with valves, liner/cylinder-head splitting, `-zHeadMin` and 2-D wedges.
- `lumpedMassWallTemperature` boundary condition in the fluid and solid regions of multi-region cases (gates lumpedSolids and fluidRoomLumped).
- `vela mapFieldsPar` maps fields conservatively between meshes (overlap volumes and patch overlap areas), matching OpenFOAM v1912's mapFieldsPar with `-consistent`.
- Docs: a [Migrating from OpenFOAM](docs/migrating-from-openfoam.md) guide and a [supported-features matrix](docs/features.md) of applications, utilities, boundary conditions, turbulence models, fvOptions, function objects, schemes and linear solvers, with links to the validation gates. The matrix is generated by `ci/docs/features.py` from `vela -help` and the code; CI warns when it is out of date and the release PR regenerates it.
- `outletMappedUniformInletHeatAddition` temperature boundary condition (outlet temperature recirculated to an inlet with a heat input), validated on the rhoPimpleFoam/RAS/TJunction tutorial.
- `overBuoyantPimpleDyMFoam` with the kOmegaSST and realizableKE turbulence models (kOmegaSST interpolates its wall distance in the interpolated cells, as OpenFOAM v1912).
- `overRhoPimpleDyMFoam`: rhoPimpleFoam on moving overset meshes (laminar, kEpsilon and realizableKE;
  correctPhi with overset pcorr rows, cellMask/faceMask masking, rhoUf
  blending, interpolated rAU, dpdt with the mesh flux), validated against
  OpenFOAM v1912 on the twoSimpleRotors tutorial
  (`tests/compressible/overset_validation.sh`, ~5e-10).
- `overRhoSimpleFoam`: rhoSimpleFoam on overset meshes (laminar,
  kEpsilon and realizableKE; masked momentum predictor, interpolated A and H, faceMask on
  rhorAUf, oversetAdjustPhi), validated against OpenFOAM v1912 on the
  hotCylinder tutorial (`tests/compressible/overset_validation.sh`, ~5e-11).
- `PDRFoam`: premixed and partially premixed combustion in congested regions, with the porosity/distributed resistance obstacle model (`betav`-weighted equations, explicit momentum with the drag tensor, `PDRkEpsilon`, the `basic` drag, the transport Xi model with the PDR XiEq/XiG models, SCOPE flame speed) and the `activePressureForceBaffleVelocity` pressure-relief baffle. Validated against OpenFOAM v1912 on the flamePropagationWithObstacles tutorial, a variant whose baffle opens, and a restart (fields to about 1e-12; `tests/combustion/pdr_validation.sh`).
- `uniformInletOutlet` on tensor fields (a constant `uniformInletValue`).
- `vela PDRsetFields` prepares PDRFoam blockage, drag and flame-wrinkling fields, blocked face/cell sets and `PDRMeshDict` from obstacle dictionaries, matching OpenFOAM v1912's PDRsetFields byte for byte.
- `vela plot3dToFoam` converts ASCII multi-block PLOT3D grids to the same polyMesh as OpenFOAM v1912 (`-scale`, `-2D`, `-singleBlock`, `-noBlank`).
- Mesh-motion point conditions `angularOscillatingDisplacement`, `angularOscillatingVelocity`, `oscillatingVelocity`, `waveDisplacement`, `timeVaryingUniformFixedValue` and `zeroFixedValue` for the Laplacian motion solvers, matching OpenFOAM v1912 (gate `pointMotionBC`).
- The `tableFile` Function1 type (an openFoam-format table file).
- `vela polyDualMesh`: converts a tetrahedral, hexahedral or mixed mesh to its polyhedral dual, with zones and start-time volume fields mapped. The mesh, zones, fields and log are identical to OpenFOAM v1912's.
- `vela profilingSummary`, `vela foamHelp`, `vela smapToFoam`, `vela engineCompRatio`, `vela noise` (pointNoise) and `vela foamToTetDualMesh`, matching OpenFOAM v1912's utilities (gate `postprocessingUtilities`: logs and written files compared with v1912).
- fireFoam `reactingOneDim` pyrolysis regions: solid reactions (explicit
  or integrated with the `ode` chemistry solver's `seulex`),
  column mesh motion (`moveMesh`), in-depth radiation and the
  `fixedIncidentRadiation` temperature condition, with the gas frozen or
  coupled to the solved gas through `compressible::turbulentTemperatureRadCoupledMixed`,
  the panel's emissivity (`solidAbsorption` walls of grey fvDOM),
  `mappedFlowRate` and `totalFlowRateAdvectiveDiffusive`. Validated
  against v1912 on simplePMMApanel, its restart, a wood/char panel and a
  coarse oppositeBurningPanels (about 1e-12).
- Function objects `psiReactionThermoMoleFractions` / `rhoReactionThermoMoleFractions` (`X_<specie>` fields) and `psiSpecieReactionRates` / `rhoSpecieReactionRates` (volume-averaged reaction rates per reaction and specie, all cells or a cellZone), matching OpenFOAM v1912 on the reacting gates (including its one-step lag of the written mole fractions).
- Function objects `psiReactionsSensitivityAnalysis` (chemFoam: production/consumption tables and their time integrals per reaction and specie) and `XiReactionRate` (XiFoam: `St` and `wdot` fields), matching OpenFOAM v1912.
- `rhoCentralDyMFoam`: rhoCentralFoam on moving meshes (fluxes relative to
  the mesh motion, absolute pressure work, old cell volumes; time step from
  the previous step's Courant number), validated against OpenFOAM v1912 on
  the movingCone tutorial (`tests/compressible/rho_central_validation.sh`).
- `vela setExprBoundaryFields` sets boundaryField entries from OpenFOAM v1912 patch expressions (setExprBoundaryFieldsDict, `-backup`, `-dry-run`), writing the same field files as OpenFOAM's setExprBoundaryFields.
- `vela setExprFields` sets fields from OpenFOAM v1912 volume expressions (setExprFieldsDict: variables, conditions, created fields), writing the same fields as OpenFOAM's setExprFields.
- `sonicDyMFoam`: sonicFoam on moving meshes (correctPhi, rhoUf, relative
  `phid`, adjusted time step), validated against OpenFOAM v1912 on the
  movingCone tutorial with and without correctPhi
  (`tests/compressible/sonic_validation.sh`, ~4e-9).
- `vela star4ToFoam` converts PROSTAR v4 meshes (mixed shapes, polyhedra, baffles, cell tables, monitoring zones) to the same `constant/` files as OpenFOAM v1912.
- Surface film evaporation in `reactingParcelFoam` (`phaseChangeModel standardPhaseChange` of a `thermoSingleLayer` film): the film evaporates or boils into the gas next to the wall, and the vapour feeds the gas continuity, pressure, vapour specie and energy equations; validated on the rivuletPanel tutorial with a 350 K film and the gas solved.
- `thermoSingleLayer` surface films in `reactingParcelFoam`: the film energy equation with liquid properties from the gas thermo's `liquids` (`filmThermoModel liquid`, `filmViscosityModel liquid`), wetting by `deltaWet` or `hydrophilic`, and constant heat transfer coefficients to the gas and the wall; validated on the rivuletPanel tutorial with a warm film. The film also takes the mass, momentum, pressure and energy of parcels it absorbs (used by the cloud's film model).
- `nutkFilmWallFunction` and `alphatFilmWallFunction` on the gas side of a surface film: the wall's turbulent viscosity and thermal diffusivity from log laws blown by the film's evaporation; validated against OpenFOAM with an evaporating film under a kEpsilon gas.
- Surface films on walls in `reactingParcelFoam` (`constant/surfaceFilmProperties`): the `kinematicSingleLayer` film region (constant film properties, laminar film shear, thermocapillary and contact-angle forces, film Courant number in the adaptive time step, restart), validated on the rivuletPanel tutorial. `reactingParcelFoam` also runs with `solvePrimaryRegion no` and inactive clouds, and sets no pressure reference in closed domains, as OpenFOAM.
- `symmTensorSemiImplicitSource` and `symmTensorFixedValueConstraint` fvOptions. The Reynolds-stress equation (LRR, SSG, DeardorffDiffStress) and the Maxwell viscoelastic stress equation now apply fvOptions sources, constraints and corrections, as OpenFOAM v1912 does. Validated against v1912 in the fvOptions gate (`reynoldsStress`, `maxwellSigma`, ~1e-11).
- Boundary condition `syringePressure`, matching OpenFOAM v1912, including
  restarts from the written syringe mass.
- `tabulated6DoFMotion` solid-body motion function: translations and Euler
  angles about `CofG` read from a `timeDataFileName` table and spline
  interpolated as in OpenFOAM v1912. Validated on the `sloshingTank3D6DoF`
  tutorial in `tests/multiphase/openfoam_validation.sh`.
- `vela netgenNeutralToFoam`, `vela tetgenToFoam` and `vela mshToFoam` convert Netgen neutral, TetGen and Adventure meshes to the same polyMesh as OpenFOAM v1912.
- `vela adiabaticFlameT`, `mixtureAdiabaticFlameT`, `equilibriumFlameT` and `equilibriumCO` give the same output as OpenFOAM v1912's thermophysical utilities (janaf species from OpenFOAM's `etc/thermoData`).
- Vector jump cyclics: `fixedJump` and `uniformJump` on vector fields, and the `swirlFanVelocity` fan swirl condition, validated against OpenFOAM v1912 on TJunction with a swirling fan (gate `TJunctionSwirlFan`).
- `vela vtkUnstructuredToFoam` converts legacy ASCII VTK unstructured grids to the same polyMesh as OpenFOAM v1912.
- `vela wallFunctionTable` writes the u+ against Re table of tabulated wall functions (SpaldingsLaw, general), byte-identical to OpenFOAM v1912's wallFunctionTable.
- `wallHeatTransfer` temperature boundary condition (ambient temperature through a wall heat transfer coefficient) in the compressible solvers, validated against OpenFOAM v1912 on a buoyantPimpleFoam hotRoom.
- interFoam wave generation, matching OpenFOAM v1912: the `waveVelocity` and
  `waveAlpha` boundary conditions with all the
  `waveModels` (StokesI, StokesII, StokesV, cnoidal, streamFunction,
  solitary, Grimshaw, McCowan, irregularMultiDirectional) and
  `shallowWaterAbsorption`; the `waveMaker` point patch for flap, piston and
  multi-paddle wave makers and solitary paddles; and the
  `multiphaseMangrovesSource` / `multiphaseMangrovesTurbulenceModel` fvOptions.
  The interFoam `laminar/waves` tutorials are validated against v1912
  (`tests/multiphase/waves_openfoam_validation.sh`).
- `vela writeMeshObj` writes a mesh's points, edges, centres, patches, cells and sets as OBJ files, byte for byte as OpenFOAM v1912's writeMeshObj.
- `XiEngineFoam`: premixed and partially premixed combustion (XiFoam's b-Xi model) in an internal combustion engine, on a layered engine mesh with crank-angle time (`engineType crankConRod`, also accepted by `coldEngineFoam` now). Validated against OpenFOAM v1912 on the kivaTest tutorial, an ignition variant and a restart (fields to about 1e-10; `tests/combustion/xi_engine_validation.sh`).

### Changed

- The four-way benchmark runs SPUMA with its GPU-ported smoothers and
  preconditioners (twoStageGaussSeidel, aDIC, ...) instead of the CPU-only
  classic ones; `SPUMA_STOCK=1` keeps the cases unchanged.
- CI on `main` keeps only the newest waiting run: a run that has started
  still finishes, but merges in quick succession no longer queue a full run
  each, which held pull request checks for hours. The OpenFOAM gate jobs may
  run up to 120 minutes.

### Fixed

- Dictionary words may contain `[` and `]` after their first character, as in OpenFOAM (OpenFOAM's `etc/thermoData` specie `H3PO3__[P(OH)3]` stopped the reader).
- `coldEngineFoam`: the layered engine mesh no longer makes the flux absolute and relative around each move. OpenFOAM v1912 never does (it looks the flux up in the wrong registry), so cases with `pistonLayers` drifted from it at about 1e-7; they now agree to about 1e-10.
- `fieldAverage` no longer reports `restartOnOutput off` or `periodicRestart off` as ignored settings (off is what VelaCFD does), so such cases run with `-strict`.
- `-strict` no longer flags `tolerance`, `relTol`, `maxIter` and `minIter`
  of a GAMG preconditioner as unread: OpenFOAM v1912 reads them too (and
  always runs `nVcycles` V-cycles), as in the `nozzleFlow2D`,
  `cavitatingBullet` and `damBreak4phaseFine` tutorials.
- kOmegaSST and the inletOutlet-type conditions at the first time step: the omega boundary conditions now update their coefficients before `CDkOmega` (as OpenFOAM's `omega_.boundaryFieldRef().updateCoeffs()`), and an inletOutlet-type condition read from a file has a zero snGrad until its first update (OpenFOAM's dictionary constructors). A gradient of k or omega next to a `turbulentMixingLengthFrequencyInlet` or `turbulentIntensityKineticEnergyInlet` in the first step was off by up to 1e-6.
- VOF on moving meshes with `nAlphaSubCycles > 1`: MULES (limiter, explicit
  update and surface integrals) now uses the sub-cycle cell volumes
  interpolated between the old and new mesh, as OpenFOAM does. Full cells
  no longer drift by 1e-9 to 1e-5.
- MULES no longer zeroes the limiter on wedge faces: OpenFOAM v1912 leaves them unlimited (its zeroing assignment does nothing), which changes results when fluid crosses the wedge faces (swirl).
- CI's OpenFOAM result cache keys runs on the case's directories too
  (empty ones included) and replays the directories a run created or
  removed, so cases that differ only by an empty directory no longer share
  a result.
- rhoCentralFoam no longer writes a `dpdt` field (it has no dp/dt term).
- Decomposed runs no longer stop with "needs a value" when a processor holds no faces of a patch whose condition requires a `value` entry (fixedNormalInletOutletVelocity, waveSurfacePressure, pressureInletOutletParSlipVelocity, outletMachNumberPressure, wave conditions, lumpedMassWallTemperature, ...): decomposePar writes `value nonuniform 0()` there. potentialFreeSurfaceFoam on 2 and 4 processors now matches OpenFOAM v1912's parallel runs to round-off.

### Performance

- CI: the CPU backend jobs use ccache like the CUDA and gate builds, so pull requests rebuild only what changed.
- Lagrangian clouds: injected parcels are appended to the cloud on the GPU instead of copying the whole cloud to the host and back every step (Goldschmidt DPMFoam: ~110 MB of transfers per step removed). Results are unchanged.
- Lagrangian clouds: the per-cell parcel lists of pair collisions and the per-cell momentum-source lists of coupled clouds are built on the GPU every sub-step instead of on the host (DPMFoam Goldschmidt copied ~98 MB per step to the host for them). The lists, and so the results, are unchanged.

## [0.5.0] - 2026-12-10

### Highlights

`vela` now runs 69 OpenFOAM v1912 applications (57 in 0.4.0). Every item is
checked against OpenFOAM v1912.

- **New solvers:** adjointOptimisationFoam (sensitivity maps and the
  shape optimisation loop), reactingParcelFoam and sprayFoam,
  potentialFreeSurfaceFoam and potentialFreeSurfaceDyMFoam,
  compressibleMultiphaseInterFoam, overInterDyMFoam and
  overBuoyantPimpleDyMFoam, rhoReactingBuoyantFoam and coldEngineFoam,
  mdFoam and mdEquilibrationFoam, magneticFoam and mhdFoam.
- **Utilities:** reconstructParMesh, mergeOrSplitBaffles, createZeroDirectory,
  chemkinToFoam, PDRblockMesh, foamDictionary, patchSummary,
  extrudeToRegionMesh, view-factor tools and more surface tools; blockMesh
  projects vertices and edges onto geometry.
- **Multiphase:** wall boiling, IATE, Henry dissolution, Lahey turbulence,
  granular phases, MRF, face momentum and fvOptions in the reacting Euler
  solvers.
- **Meshes:** adaptive refinement in decomposed runs, in rhoPimpleFoam,
  interFoam without correctPhi, and on wedge, zoned and cyclic meshes.
- **Boundary conditions and models:** outletMachNumberPressure,
  swirlInletVelocity, mappedVelocityFlux, pressurePIDControlInletVelocity,
  the jump cyclics, kLowReWallFunction, fixedShearStress, the Maxwell
  viscoelastic model and the remaining nut wall functions.
- **Performance:** fewer kernels per GAMG V-cycle.
- **CI:** the OpenFOAM validation gates run in parallel shards (about 3 h
  to about 20 min per runner), and pull requests reuse OpenFOAM's results
  when a case is unchanged.

### Added

- `adjointOptimisationFoam` (first stage): a single-run continuous adjoint
  of steady flow driven by `system/optimisationDict`, with the `PtLosses`,
  `force` and `moment` objectives, the adjoint inlet, outlet, wall and
  far-field conditions, adjoint transpose convection and `surfacePoints`
  sensitivity maps (`pointSensNormal<solver>ESI`, all surface files with
  `writeAllSurfaceFiles`) through the adjoint mesh movement. Laminar and
  `adjointSpalartAllmaras` (with the adjoint eikonal distance
  sensitivities and the `nutUSpaldingWallFunction` adjoint terms).
  Control-point sensitivities of volumetric B-spline morphing boxes
  (`volumetricBSplines`, `volumetricBSplinesFI`, `multiple`), and the
  `steadyOptimisation` shape optimisation loop (steepest descent,
  conjugate gradient, BFGS, DBFGS, LBFGS and SR1 updates, Armijo line search, volumetric B-spline mesh movement). Several adjoint
  solvers per primal (`useSolverNameForFields`), the `partialVolume`
  objective and constrained optimisation (`isConstraint` solvers with the
  `SQP` and `constraintProjection` updates).
  Validated against v1912 on the laminar sbend and naca0012 (drag, lift,
  moment) and turbulent sbend and naca0012 lift tutorials (about 3e-10).
- `wallDist` `method advectionDiffusion` (v1912's Eikonal-like correction
  of the meshWave distance) for the turbulence models that use the wall
  distance.
- `dynamicRefineFvMesh` on meshes with `cyclicAMI` patches: each side is
  refined on its own and the AMI weights are rebuilt on every new mesh, as
  in OpenFOAM v1912.
- `dynamicRefineFvMesh` on meshes with `cyclic` or `cyclicSlip` patches,
  translational or rotational: partner faces are split with their neighbours and 2:1
  consistency holds across the coupling, as in OpenFOAM v1912; restarts
  from a refined cyclic mesh work both ways between OpenFOAM and VelaCFD.
- Adaptive mesh refinement (`dynamicRefineFvMesh`) in decomposed (`-parallel`) runs, matching OpenFOAM v1912 per processor: per-processor refinement candidates, global consistency and buffer layers, and v1912's stale processor-patch values after a topology change; decomposed runs also restart from the processor meshes OpenFOAM or Vela wrote, and carry cell, face and point zones (gates cavityRefineParallel, cavityRefineParallelRestart, cavityRefineParallelFromVela, cellZoneRefineParallel, prismRefineZonesParallel, prismRefineZonesParallelRestart).
- More function objects run with adaptive refinement: the field
  operations (mag, components, grad, add, ...), PecletNo, zeroGradient,
  surfaceInterpolate, flux, fieldExtents, histogram, writeDictionary,
  systemCall, abort and sets (cell interpolation, sampled again on each
  refined mesh).
- `interFoam` adaptive refinement with `correctPhi no`: the mapped interface
  normal flux `nHatf` is used in the first alpha solve after a change, as in
  OpenFOAM v1912 (matches to 1e-10 through refinement and unrefinement).
- `dynamicRefineFvMesh` with turbulence models in `interFoam` (as in the RAS
  motorBike tutorial). Refined meshes are now numbered as OpenFOAM v1912
  numbers them (points, cells and boundary faces), which the `meshWave`
  wall distance depends on.
- Adaptive refinement starting from a `constant/polyMesh` that is itself
  refined (by `refineHexMesh`, with `cellLevel`, `pointLevel` and
  `refinementHistory`): its cells can be unrefined, as in OpenFOAM v1912
  (matches to 1e-10, also on restart).
- `rhoPimpleFoam` adaptive refinement with the RAS models `kEpsilon`,
  `RNGkEpsilon`, `realizableKE`, `kOmega` and `kOmegaSST` (wall functions and
  `alphat` mapped), matching OpenFOAM v1912 to 1e-10.
- `dynamicRefineFvMesh` adaptive refinement and unrefinement in laminar
  `rhoPimpleFoam`, matching OpenFOAM v1912 to 1e-10 over 20 steps (mapped
  `divrhoU` and `rhoUf`, compressible `correctPhi`, mapped thermo fields and
  old-time levels), also when restarting from a refined mesh.
- `dynamicRefineFvMesh` on meshes with non-hex cells (wedge pipes with
  prisms at the axis): non-hex cells are protected from refinement and
  written to the `protectedCells` cellSet, as in OpenFOAM v1912.
- `dynamicRefineFvMesh` on meshes with faceZones and pointZones, which
  follow the refinement as in OpenFOAM v1912.
- `vela blockMesh` projects vertices and edges onto cylinder and sphere `geometry` as OpenFOAM v1912 does (sloshingCylinder now identical); projected faces are still refused.
- `vela chemkinToFoam`: converts CHEMKIN III mechanism and thermodynamics files to OpenFOAM's `reactions`/`thermo` files, byte-identical to v1912 on every tutorial mechanism.
- Solvers read CHEMKIN files directly (`chemistryReader chemkinReader`, the v1912 default) instead of refusing them; the chemFoam h2 tutorial runs unchanged and matches OpenFOAM to 1e-12.
- `coldEngineFoam`: cold-flow engine cylinder on a layered piston mesh
  (`constant/engineGeometry`, freePiston engine time), validated against
  v1912 on the freePiston tutorial (fields about 1e-10 at 2 ms, restart
  too).
- `compressibleMultiphaseInterFoam`: any number of compressible, non-isothermal immiscible phases with their own `heRhoThermo`, VOF with dilatation sources, a mixture continuity equation, one temperature equation and the compressible `p_rgh` equation (laminar, RAS, LES), validated against OpenFOAM v1912 on damBreak4phase and five variants (~1e-9) with must-fail and determinism gates.
- `vela createExternalCoupledPatchGeometry` writes the patch geometry files of an externalCoupled group, byte-identical to OpenFOAM v1912.
- `vela createZeroDirectory`: writes the 0/ fields (and rewrites the boundary file) from system/caseProperties and OpenFOAM's case set-up templates, matching v1912 for single- and multi-region cases and `-parallel`.
- reactingTwoPhaseEulerFoam cases: multi-component liquid phases
  (`multiComponentMixture` with const transport, hConst or eConst thermo
  and perfectFluid, rhoConst, incompressiblePerfectGas or perfectGas
  species) and the `Henry` interface composition for gas dissolving in a
  liquid. Validated against OpenFOAM v1912 on the
  bubbleColumnEvaporatingDissolving tutorial (~4e-9 over 20 steps).
- twoPhaseEulerFoam and reactingTwoPhaseEulerFoam cases: the RAS phase
  turbulence models `LaheyKEpsilon` (liquid, bubble-induced turbulence and
  viscosity) and `continuousGasKEpsilon` (gas, with `nutEff`), validated
  against OpenFOAM v1912 on a bubble column.
- Euler-Euler phase turbulence: reactingMultiphaseEulerFoam cases accept
  RAS `kEpsilon` and `kOmegaSST` and LES `Smagorinsky` and `kEqn` in each
  phase (v1912's N-phase library), and twoPhaseEulerFoam and
  reactingTwoPhaseEulerFoam cases gain `kOmegaSST` and `kEqn` phases.
  Validated against OpenFOAM v1912 to ~1e-8.
- reactingMultiphaseEulerFoam cases accept turbulent dispersion models
  (`constantCoefficient`, `LopezDeBertodano`, `Burns`, `Gosman`).
- reactingTwoPhaseEulerFoam cases: wall boiling as in the wallBoiling
  tutorials. The `compressible::alphatPhaseChangeJayatillekeWallFunction` and
  `compressible::alphatWallBoilingWallFunction` alphat walls (RPI
  partitioning with Lavieville, phaseFraction, linear or cosine partitioning,
  LemmertChawla, TolubinskiKostanchuk and Cole), the wall mass and latent
  heat transfer `wDmdt`/`wMDotL`, the `fixedMultiPhaseHeatFlux` and
  `copiedFixedValue` temperature conditions, and the `function1` saturation
  model with `csvFile` tables. Validated against OpenFOAM v1912 on the
  wallBoiling and wallBoiling1D tutorials.
- `vela extrudeToRegionMesh` extrudes face zones into a new region mesh (wall films, pyrolysis panels, baffle layers) with mappedWall coupling patches, matching OpenFOAM v1912 on every tutorial that uses it.
- `vela faceAgglomerate` agglomerates boundary faces for view-factor radiation (finalAgglom, facesAgglomeration), identical to OpenFOAM v1912.
- `vela foamDictionary` prints, queries and changes dictionary entries (`-entry`, `-value`, `-keywords`, `-set`, `-add`, `-remove`, `-diff`, `-expand`), identical to OpenFOAM v1912 on every tutorial dictionary it reads.
- `vela foamListTimes` and `vela foamListRegions` list (or remove) time directories and list regions exactly as OpenFOAM v1912 does, for scripts that call them.
- Jump cyclics on scalar fields: `fixedJump`, `uniformJump`, `fan` and
  `porousBafflePressure` (previously a cyclic with these types silently ran
  as a plain cyclic), and the `fanPressure` inlet. Validated against
  OpenFOAM v1912 on TJunctionFan (pimpleFoam) and damBreakPorousBaffle
  (interFoam).
- `kLowReWallFunction` for k and the `fixedShearStress` velocity condition, validated against OpenFOAM v1912 on pitzDaily.
- Boundary conditions `outletMachNumberPressure` (compressible solvers: choked Mach number or the A1/c1 nozzle relation for a back pressure), `swirlInletVelocity` (axial, radial and tangential components as functions of the radius), `scaledFixedValue` (another fixed-value condition times a function of time) and `phaseHydrostaticPressure` (hydrostatic value where the phase fraction is one), matching OpenFOAM v1912.
- `magneticFoam`: the magnetic field of permanent magnets given as faceZones (`psi`, `H`, `B`), matching OpenFOAM v1912 on a two-magnet test case (`tests/electromagnetics/magnets`).
- `mappedVelocityFlux` boundary condition (OpenFOAM's mappedVelocityFluxFixedValue): the sampled boundary velocity, with the patch flux overwritten by the sampled faces' flux, validated against OpenFOAM v1912 (gates `pitzDailyMappedFluxPatchFace`, `pitzDailyMappedFluxFace`).
- Maxwell viscoelastic laminar model (`laminarModel Maxwell`, transported polymer stress `sigma`) for the incompressible solvers, validated against OpenFOAM v1912 on the planarContraction and planarPoiseuille tutorials.
- Wall functions `nutkRoughWallFunction`, `nutUWallFunction`, `nutURoughWallFunction` and `nutTabulatedWallFunction` (tables from `wallFunctionTable`), with their y+ in the `yPlus` function object.
- `mdFoam`, `mdEquilibrationFoam` and `mdInitialise` (molecular dynamics of rigid multi-site molecules): run by `vela`. `mdInitialise` places the same molecules as OpenFOAM v1912, and runs match v1912 to round-off (about 3e-13 after 400 steps) on the nanoNozzle tutorial and a tethered argon/water test case. Gate `tests/lagrangian/md_validation.sh`; see `docs/md.md`.
- `vela mergeOrSplitBaffles` merges baffles (pairs of boundary faces with the same points) back into internal faces as OpenFOAM v1912 does, with `-overwrite` and `-detectOnly`; `-split` is refused for now.
- `mhdFoam`: incompressible laminar magnetohydrodynamics (PISO with the Lorentz force, induction equation with the `BPISO` flux-pressure loop), matching OpenFOAM v1912 on the hartmann tutorial (`tests/electromagnetics/em_validation.sh`).
- `vela mirrorMesh` mirrors a mesh about a plane, identical to OpenFOAM v1912.
- `overBuoyantPimpleDyMFoam` with the kEpsilon turbulence model (validated on the movingBox tutorial with its kEpsilon fields).
- `overBuoyantPimpleDyMFoam` (laminar): buoyantPimpleFoam on overset meshes in motion, validated against OpenFOAM v1912 on the movingBox tutorial (gate in `tests/heatTransfer/openfoam_validation.sh`).
- overInterDyMFoam: interFoam on moving overset meshes (cellVolumeWeight or inverseDistance stencils; solidBody or sixDoFRigidBodyMotion zones), laminar or kEpsilon, with v1912's interpolation rules for the alpha, momentum and pressure equations and its Courant-number time-step control. Validated against OpenFOAM v1912 on the twoSimpleRotors and floatingBody tutorials (tests/multiphase/over_inter_openfoam_validation.sh).
- `vela patchSummary`: OpenFOAM's per-patch boundary condition summary (patch groups, `-expand`, time selection, regions, `-parallel`), matching v1912's log including which condition types it reads as `generic`.
- `vela PDRblockMesh`: rectilinear meshes from system/PDRblockMeshDict, identical to v1912 on its three tutorials.
- `potentialFreeSurfaceDyMFoam`: potentialFreeSurfaceFoam on moving meshes (rAU field, CorrectPhi with interpolate(rAU), face velocity Uf), with the `fixedNormalSlip` and `oscillatingDisplacement` point conditions and OpenFOAM's sized patch list for `inverseDistance`. Validated against OpenFOAM v1912 on its oscillatingBox tutorial (~1e-11, including a restart).
- `potentialFreeSurfaceFoam` cases (single-phase free surface on `p_gh`):
  the `waveSurfacePressure`, `pressureInletOutletParSlipVelocity` and
  `fixedNormalInletOutletVelocity` conditions, the `scale` Function1, and
  `surfaceFieldValue` of volume fields on faceZones of boundary faces.
  Validated against OpenFOAM v1912 on the oscillatingBox tutorial (agreement
  ~1e-14 over laminar, PIMPLE, backward, fixTangentialInflow and kEpsilon
  variants, and the tutorial's own settings with its function objects).
- `pressurePIDControlInletVelocity` boundary condition: the inlet flow rate is driven by a PID controller that holds the pressure drop between two faceZones. Validated against OpenFOAM v1912 on transient and steady pitzDaily (gates `pitzDailyPIDControl`, `pitzDailyPIDControlSteady`).
- `reactingTwoPhaseEulerFoam` cases run with `PIMPLE { faceMomentum yes; }` (face momentum equations, face drag and virtual mass, face lift, wall lubrication and turbulent dispersion, drag-coupled phase fluxes), as the steamInjection tutorial ships; validated against OpenFOAM v1912 to ~3e-9. Phase pressure, MRF and fvOptions are refused with it for now.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases accept
  `scalarSemiImplicitSource` and `vectorSemiImplicitSource` fvOptions (the
  steamInjection tutorial's injection), with and without `faceMomentum`:
  mass sources enter the continuity error and the pressure equation as in
  OpenFOAM v1912. Validated against v1912 to ~3e-9.
- reactingTwoPhaseEulerFoam cases accept granular particle phases (the
  fluidisedBed tutorials): RAS `phasePressure` and `kineticTheory`,
  `implicitPhasePressure`, and the `Ergun`, `WenYu` and
  `GidaspowErgunWenYu` drags, with `faceMomentum` no and yes. Validated
  against OpenFOAM v1912 to ~1e-7 or better.
- reactingTwoPhaseEulerFoam cases: the `IATE` diameter model with the
  `wakeEntrainmentCoalescence`, `randomCoalescence`, `turbulentBreakUp`,
  `phaseChange` and `wallBoiling` sources, solved again after each energy
  corrector as v1912 does. Validated against OpenFOAM v1912 on the
  bubbleColumnIATE and wallBoilingIATE tutorials.
- `reactingTwoPhaseEulerFoam` cases accept MRF zones with `faceMomentum yes`, matching OpenFOAM v1912 (bubbleColumnMRFFace gate, L2 ~1e-10).
- reactingTwoPhaseEulerFoam cases accept MRF zones (with `faceMomentum
  no`), matching OpenFOAM v1912's frame terms in the phase momentum, the
  virtual mass and the pressure corrector.
- `reactingMultiphaseEulerFoam` cases accept `thermalPhaseChangeMultiphaseSystem`: saturation-driven interfacial phase change and wall boiling for every phase pair named in the `heatTransfer.<phase>` tables, matching OpenFOAM v1912 to ~5e-9 on the wallBoiling1D_2phase and wallBoiling1D_3phase tutorials (both walls heated).
- The `mapped` condition samples another field of the same type when its `field` entry names one (it was refused).
- `reactingMultiphaseEulerFoam` cases accept `faceMomentum yes`: per-pair face drag and virtual mass, face lift (wall-damped too), wall lubrication and turbulent dispersion fluxes, MRF zones, matching OpenFOAM v1912 to ~2e-10 on two- and three-phase bubble columns.
- reactingParcelFoam: two-way coupled reacting clouds (`coupled yes`). The
  droplets' evaporated mass, momentum and sensible enthalpy enter the
  carrier's continuity, pressure, momentum, species and energy equations,
  with OpenFOAM's explicit or semi-implicit source schemes, and are written
  as `<cloud>:rhoTrans_<specie>`, `:UTrans`, `:UCoeff`, `:hsTrans` and
  `:hsCoeff`. Validated against OpenFOAM v1912 on the parcelInBox tutorial
  made two-way (droplet to 1e-8, carrier to 4e-11 at 0.5 s).
- reactingParcelFoam cases (`vela` with `application reactingParcelFoam`):
  a compressible reacting carrier on p_rgh with one reacting multiphase
  parcel cloud, one-way coupled. Parcels carry temperature, heat capacity
  and composition, heat up with the RanzMarshall correlation and evaporate
  (liquidEvaporation, liquidEvaporationBoil) with OpenFOAM's NSRDS liquid
  properties (H2O, C7H16). Validated on the parcelInBox tutorial
  (`tests/lagrangian/reacting_validation.sh`).
- Multi-component mixtures of hPolynomial/polynomial/icoPolynomial species,
  and the `uniform` size distribution of particle injectors.
- `vela reconstructParMesh` joins processor meshes by geometric matching of their processor faces and writes the processor addressing, numbering the merged mesh exactly as OpenFOAM v1912 (zones, regions, `-fullMatch`, `-cellDist`, time selection); split cyclics (processorCyclic patches) are refused.
- `vela refineHexMesh` refines the hexahedra of a cellSet 2x2x2, identical to OpenFOAM v1912 (mesh, cellLevel, pointLevel, level0Edge, refinementHistory).
- `rhoReactingBuoyantFoam`: rhoReactingFoam with buoyancy (the p_rgh
  momentum and pressure equations of buoyantPimpleFoam), validated against
  v1912 on a buoyant counterFlowFlame2D with chemistry (about 1e-9 at 0.1 s).
- `sixDoFRigidBodyState` function object: reports the sixDoF body's centres, Euler angles, velocity and angular velocity. Matches OpenFOAM v1912 on the sixDoF gates.
- sprayFoam (`vela` with `application sprayFoam`): a compressible reacting
  carrier (psiThermo, reactingFoam's pressure equation) with a two-way
  coupled spray cloud: `coneNozzleInjection` with a `table` flow rate and
  `RosinRammler` sizes, spray parcels whose liquid properties follow their
  temperature and pressure, `ReitzDiwakar` breakup, every spray field
  written and read on restart, and the D10/D32/Dmax and penetration
  summary. Validated against OpenFOAM v1912 on the aachenBomb tutorial:
  without chemistry parcels to 1e-12 and carrier to 1e-13 over 1 ms; with
  the tutorial's chemistry (PaSR) 1e-9 before ignition and the global
  temperature and CO2 mass to ~1e-4 through ignition.
- Reacting clouds: `RanzMarshall` heat transfer with `BirdCorrection true`,
  and `cellValueSourceCorrection on` for coupled reacting clouds.
- `vela surfaceRefineRedGreen` splits every triangle of a surface into four, writing OBJ, ASCII/binary STL or VTK files byte-identical to OpenFOAM v1912.
- `vela surfaceTransformPoints` translates, rotates and scales the points of an OBJ or STL surface into an OBJ, identical to OpenFOAM v1912.
- `vela viewFactorsGen` computes view factors between agglomerated faces for the viewFactor radiation model (F, visibleFaceFaces, globalFaceFaces, mapDist, viewFactorField), identical to OpenFOAM v1912 on its tutorials.

### Changed

- Roadmap: a Meshing section with polyhedral conversion, a poly-hexcore
  mesher, tetrahedral meshing with prism inflation and surface wrapping,
  planned after snappyHexMesh.

### Fixed

- Spalart-Allmaras on moving meshes with the `advectionDiffusion` wall distance: after a move the distance iterates on from the previous one instead of restarting from the meshWave predictor, as OpenFOAM v1912 does.
- In the step after an unrefinement, the gradient's boundary values (in
  the viscous stress term) took the snGrad of `zeroGradient` and `mixed`
  faces from their mapped values instead of the condition, so merged cells
  of unequal size differed from OpenFOAM by about 1e-5.
- Compressible solvers no longer write `dpdt` (nor read it on restart) on a
  static mesh; OpenFOAM v1912 does so only on dynamic meshes, and a restart
  from a written `dpdt` started the energy equation with a different dp/dt.
- `$variables` inside entry values now match literal keywords only, as in OpenFOAM: a `value $internalField;` next to a `".*"` patch entry no longer picks up that dictionary (`$name;` entries still match regular expressions).
- Adaptive mesh refinement numbers new edge points in OpenFOAM's order on meshes whose points are all on the boundary (2-D meshes), as v1912 does.
- Meshes with more than a few million faces no longer crash during setup on hosts with more than about 100 CPU threads (a 32-bit overflow when splitting host-side geometry loops over threads; seen on pitzDaily refined 20 x 20, 4.9M cells, on a 128-thread GPU server).
- k-epsilon models: a `mapped` epsilon condition on a patch before the
  first `epsilonWallFunction` patch now samples the near-wall cells before
  the wall function sets them, as OpenFOAM's patch-by-patch update does
  (the wallBoiling tutorial's mapped inlet).
- k-omega SST models: a `mapped` omega condition on a patch before the
  first `omegaWallFunction` patch now samples the near-wall cells before
  the wall function sets them, as OpenFOAM's patch-by-patch update does
  (wallBoiling with kOmegaSST phases: 5e-4 to 6e-7 against v1912).
- multiphaseInterFoam (and compressibleMultiphaseInterFoam) restarts read `alphaContactAngle` `thetaProperties` in the sized-list form OpenFOAM writes (`6 ( ... )`).
- The energy field of a thermo keeps the `overset` patch type of T (it became a gradient condition, so the energy equation skipped the overset interpolation rows).
- `reactingTwoPhaseEulerFoam` cases: the first old level of the first phase fraction now has the evaluated boundary values (OpenFOAM stores it after the first boundary evaluation), not the file's.
- reactingTwoPhaseEulerFoam cases: the first time step's virtual-mass
  derivative `DUDt` and kinetic energy `K` now see the updated velocity
  conditions (such as `interstitialInletVelocity`), as in OpenFOAM v1912,
  instead of the values read from the start time.
- `reactingMultiphaseEulerFoam` cases: a `calculated` phase-fraction patch keeps the value the fraction-sum correction gives it, as in OpenFOAM v1912 (Vela restored the file value at the next boundary update, which changed the outlet density of the wall-boiling tutorials).
- Reacting clouds: the evaporation models read the carrier gas composition
  of the parcel's own cell (they read cell 0's, which only gave the right
  answer when the composition was uniform).
- The pressure reference (`pRefCell`) now uses the reference cell's
  diagonal without the coupled patches' coefficients, as OpenFOAM does. With
  non-matching `cyclicAMI` faces in a closed domain the level of `p` differed
  from OpenFOAM by up to about 1e-4 of its range; it now agrees to round-off.
- sixDoFRigidBodyMotion: points of mesh regions not connected to the body's patches (other overset zones) no longer move, as in OpenFOAM.
- Moving meshes: face swept volumes (the mesh flux meshPhi) now use
  OpenFOAM v1912's arithmetic, so meshPhi agrees to the last place.
- XiFoam and XiDyMFoam restarts no longer read `rho` from the start time;
  like v1912 they start from `thermo.rho()`.
- `epsilonWallFunction` and `omegaWallFunction` start from the wall cells'
  values, as OpenFOAM does, so a `value uniform 0` written by createBaffles
  no longer triggers bounding at the start; `coupleGroup` entries that
  createBaffles copies into patch fields are accepted.
- `waveSurfacePressure`: the wave height in the first time step now follows OpenFOAM v1912 (its old time level is stored again at the second update), and setting `fixedFluxPressure` gradients no longer re-evaluates the other `p_gh` conditions.
- zeroGradient patches: the boundary gradient uses a zero normal gradient even when the stored face values are stale (e.g. on the zeroGradient side patches of an overset zone after the mesh update interpolates its cells again), as OpenFOAM does. overInterDyMFoam on the floatingBodyWithSpring tutorial now matches OpenFOAM v1912.

### Performance

- CI reuses OpenFOAM's results on pull requests when the case and the
  OpenFOAM package are unchanged (`ci/openfoam-gates/of_cache.py`: the key
  is every file of the case, the solver's arguments and the OpenFOAM
  version). Runs on `main` always run OpenFOAM and save fresh results;
  parallel runs, coupled cases and cases that include files from outside
  the case are never cached.
- CI runs the OpenFOAM validation gates in parallel: vela is built once
  (with ccache on pull requests), and the gates, listed in
  `ci/openfoam-gates/gates.toml`, run on eight runners. The utilities and
  solver gates are split by case group (`VELA_CASES` /
  `VELA_SKIP_CASES`). Every gate still runs on every PR; runs on `main`
  build without the cache. The CUDA compile jobs use ccache too.
- GAMG V-cycles launch about 20 fewer kernels per cycle when levels are pre-smoothed (the PCG+GAMG `krylovAcceleration` preconditioner): the residual is computed inside the restriction, prolongation and correction are one kernel, the restriction zeroes the coarser level's start vector, and odd block-local sweep counts no longer end in a copy. Results are bit-identical.
- `krylovAcceleration`: the GAMG preconditioner now sweeps once before and once after the coarse correction on every level unless the solver entry sets `nFinestSweeps`, `nPostSweeps` or `maxPostSweeps`. pitzDaily r3 transient on an A100: 44.3 to 27.5 ms/step (brae: 34). The default (OpenFOAM-matching) path is unchanged.

## [0.4.0] - 2026-12-08

### Highlights

`vela` now runs 57 OpenFOAM v1912 applications and the common case-setup
utilities, so a typical case can be meshed, set up, run and post-processed
without OpenFOAM installed. Every item is checked against OpenFOAM v1912.

- **Utilities:** `vela blockMesh`, `checkMesh`, `decomposePar` (including
  scotch) and `reconstructPar`, `topoSet`, `createPatch`, `subsetMesh`,
  `changeDictionary`, `foamToVTK`, `mapFields`, `transformPoints`,
  `extrudeMesh`, `mergeMeshes`, `renumberMesh`, `refineMesh`,
  `setAlphaField` and `surfaceFeatureExtract`.
- **Lagrangian particles:** particle tracking on the GPU,
  icoUncoupledKinematicParcelFoam, DPMFoam and MPPICFoam.
- **New solver families:** dsmcFoam (with dsmcInitialise),
  electrostaticFoam, thermoFoam, boundaryFoam, dnsFoam and shallowWaterFoam.
- **Combustion:** fireFoam (fires and diffusion flames) and chemFoam.
- **Compressible:** rhoPimpleAdiabaticFoam and sonicLiquidFoam.
- **Multiphase:** reactingMultiphaseEulerFoam, and phase turbulence,
  turbulent dispersion, thermal and interface-composition phase change in
  the reacting Euler solvers.
- **Heat transfer:** reacting fluid regions and steady solids in
  chtMultiRegionFoam, solidification and melting, more interRegion heat
  transfer and porosity, fvDOM bands and external solar loads.
- **Turbulence:** the low-Reynolds, nonlinear and transition RAS models of
  v1912.
- **Moving meshes:** six-DoF and rigid-body motion driven by the flow
  (including decomposed and compressible runs), and moving-mesh MRF zones.
- **Performance:** in-place updates of automatic CUDA graphs, and larger
  chemistry chunks on GPUs.

### Added

- rhoPimpleAdiabaticFoam cases (`velaRhoPimpleAdiabatic`, or `vela` with
  `application rhoPimpleAdiabaticFoam`): transient weakly compressible,
  isentropic flow for low Mach number aeroacoustics. Validated against
  OpenFOAM v1912 on the rutlandVortex2D tutorial (new gate
  `tests/compressible/adiabatic_validation.sh`).
- sonicLiquidFoam cases (`velaSonicLiquid`, or `vela` with
  `application sonicLiquidFoam`): transient laminar flow of a liquid with
  constant compressibility. Validated against OpenFOAM v1912 on the
  decompressionTank tutorial (new gate
  `tests/compressible/sonic_liquid_validation.sh`).
- `backward <coefficient>` ddt scheme: the fixed `ddtCorr` coupling
  coefficient (ddtPhiCoeff) of OpenFOAM v1912.
- `dynamicRefineFvMesh` on 2-D (`empty`) meshes, refined in 3-D as
  OpenFOAM v1912 does.
- `dynamicRefineFvMesh` on meshes with cellZones (kept through refinement
  and unrefinement, as OpenFOAM v1912 does), so MRF zones and zone-based
  fvOptions work with adaptive refinement; refined meshes are written
  with their zones.
- Function objects now run with adaptive refinement (`dynamicRefineFvMesh`) and follow the mesh as OpenFOAM v1912 does: probes find their cells again, `surfaceFieldValue` rewrites its header after each change, and `fieldAverage` means are mapped like the solver's fields. Supported: probes, forces, forceCoeffs, fieldMinMax, volFieldValue, surfaceFieldValue (patch), fieldAverage, solverInfo/residuals, vorticity, Q, CourantNo, enstrophy, pressure, wallShearStress, yPlus, writeObjects, timeInfo and continuityError.
- Adaptive mesh refinement (`dynamicRefineFvMesh`) in `pimpleFoam` now runs with the `realizableKE` turbulence model, matching OpenFOAM v1912 to round-off through refinement and unrefinement.
- Adaptive refinement now writes `refinementHistory` and `level0Edge` next to `cellLevel`/`pointLevel`, so OpenFOAM's `dynamicRefineFvMesh` can restart from a mesh refined by VelaCFD.
- `dynamicRefineFvMesh` runs restart from a refined mesh written in a time
  directory, including later unrefinement of its refined cells, as
  OpenFOAM v1912 does.
- `vela blockMesh`: OpenFOAM's blockMesh (multi-block hex meshes, simple,
  edge and multi-segment grading, arc/polyLine/spline edges, collapsed
  blocks, default patches, cyclic ordering). The polyMesh is identical to
  OpenFOAM v1912's for all 276 tutorial blockMeshDicts it can build
  (tests/utilities/openfoam_validation.sh, section blockMesh).
- `boundaryFoam` (1D fully developed channel flow at a mean velocity
  `Ubar`, with the Reynolds stress `R` and the raw profile graphs),
  validated against OpenFOAM v1912 on the boundaryWallFunctions and
  boundaryLaunderSharma tutorials (fields and graphs agree to about 1e-10).
- `vela changeDictionary`: OpenFOAM's changeDictionary (merge entries into boundary and field files, with patch groups and regular-expression keys), identical to OpenFOAM v1912 on every tutorial call.
- `vela checkMesh`: OpenFOAM's checkMesh report (default checks) and the
  sets it writes, matching OpenFOAM v1912 on 15 tutorial meshes
  (tests/utilities/openfoam_validation.sh, section checkMesh).
- `chemFoam`: the chemistry of one homogeneous cell at constant pressure or constant volume (`constant/initialConditions`, mole or mass fractions, `adjustTimeStep`), with `chemFoam.out`, matching OpenFOAM v1912 on the converted h2 and GRI-Mech tutorials.
- chtMultiRegionFoam: reacting fluid regions (species transport, chemistry and the laminar/PaSR/EDC combustion models, as in the reverseBurner tutorial) and steady (`steadyState`) solid regions in transient runs.
- `sixDoFRigidBodyMotion` and `rigidBodyMotion` in `rhoPimpleFoam`: the fluid force takes the pressure in Pa and the compressible viscous stress, matching OpenFOAM v1912.
- `vela createBaffles`: OpenFOAM's createBaffles (baffles from face zones or a plate, patchPairs or named master/slave patches, field patches written as OpenFOAM writes them), identical to OpenFOAM v1912 on 10 of the 11 tutorial calls that run here (STL surfaces are refused).
- `vela createPatch`: OpenFOAM's createPatch (patches from patches or face
  sets, cyclic neighbour halves reordered, empty patches removed). The
  written polyMesh matches OpenFOAM v1912 on pitzDaily, every patch type
  and 11 tutorial createPatchDicts (tests/utilities/openfoam_validation.sh,
  section createPatch).
- `vela decomposePar` and `vela reconstructPar`: split a case into
  processor directories and join the fields back without OpenFOAM
  installed. Methods simple, hierarchical and manual; meshes, addressing,
  zones, sets, fields and `-cellDist` output match OpenFOAM v1912 file for
  file (tests/utilities/openfoam_validation.sh, section decompose).
- `vela decomposePar` method scotch (Scotch, CeCILL-C, optional build
  dependency `libscotch-dev`): a balanced, reproducible split of the cell
  graph. It is not OpenFOAM's scotch split, and the log says so.
- `sixDoFRigidBodyMotion` and `rigidBodyMotion` in decomposed runs: the body force is summed over the processors and the mesh motion weight uses the nearest body point on any processor.
- Mesh-motion solver `displacementSBRStress` (solid-body-rotation stress),
  matching OpenFOAM v1912.
- `dnsFoam`: isotropic turbulence in a periodic box, with OpenFOAM v1912's
  random forcing reproduced draw for draw, the `k`/`epsilon`/`U.f` log
  lines and the `graphs/<time>/Ek.xy` energy spectrum. Validated against
  v1912 on the boxTurb16 tutorial (about 2e-13).
- The `cubic` interpolation scheme for convection (`Gauss cubic`), exact
  against v1912 on a graded cavity.
- `dsmcFoam` and `dsmcInitialise` (direct simulation Monte Carlo): run by `vela`, reproducing OpenFOAM v1912 exactly (same random numbers, same parcels and fields) on the freeSpaceStream, supersonicCorner and wedge15Ma5 tutorials; VHS and Larsen-Borgnakke collisions, specular, Maxwellian and mixed walls, FreeStream inflow. Gate `tests/lagrangian/dsmc_validation.sh`; see `docs/dsmc.md`.
- `electrostaticFoam`: electric potential and space-charge density (`constant/physicalProperties` `epsilon0`, `k`), matching OpenFOAM v1912 on the chargedWire tutorial (`tests/electromagnetics/em_validation.sh`).
- `#eval` scalar expressions in dictionaries (`#eval{ }`, quoted and `#{ #}` forms, `$variables`, the usual math functions), with `$variables` entering the expression at OpenFOAM's stream precision. `vela blockMesh` now builds the five tutorial meshes that use `#eval`.
- viewFactor radiation with several bands and with a solarLoad model inside
  (`useSolarLoad`, the externalSolarLoad tutorial): each band's absorbed
  direct and reflected sunlight joins that band's wall fluxes, as v1912.
- solarLoad reflected rays (`useReflectedRays true`): specular reflection
  from `opaqueReflective` walls in v1912's discrete directions,
  written as `qreflective_<band>`. The simpleCarSolarPanel tutorial now
  runs with its reflected rays.
- `externalWallHeatFluxTemperature` on multi-region outer walls (power,
  flux and coefficient modes, layers, emissivity, relaxation).
- `thermalInertia` in `turbulentTemperatureRadCoupledMixed` (serial runs).
- Validated against OpenFOAM v1912: the externalSolarLoad tutorial, the
  car tutorial with reflections and new wallSolids/wallSolidsInertia CHT
  cases (4e-9 or better, each with a must-fail control).
- `vela extrudeMesh`: OpenFOAM's extrudeMesh from patches (linearNormal, linearDirection and wedge models, flipNormals, expansion ratio, zones carried over), identical to OpenFOAM v1912 on the gate cases and the tutorial calls.
- `fireFoam`: buoyant fires and turbulent diffusion flames (singleStepReactingMixture with the EDM and infinitelyFastChemistry combustion models, explicit or semi-implicit), fvDOM/P1 radiation before the energy equation, the hydrostatic initialisation of `p_rgh` from `ph_rgh`, `pRef`, and fireFoam's adjustable time step. Validated against OpenFOAM v1912 on smallPoolFire2D (`tests/combustion/fire_validation.sh`).
- `greyMeanAbsorptionEmission` for fvDOM radiation (species polynomial absorption, `EhrrCoeff` emission from the heat release).
- `prghTotalHydrostaticPressure` boundary condition.
- `vela foamToVTK`: OpenFOAM's foamToVTK (VTK XML for ParaView) without
  OpenFOAM installed. The files are byte-identical to OpenFOAM v1912's,
  polyhedra and cyclic patches included (tests/utilities/openfoam_validation.sh,
  section foamToVTK).
- fvDOM radiation in several bands (`multiBandZoneAbsorptionEmission`,
  `wideBandDiffusiveRadiation` walls) and with the sun's direct beam
  (`useExternalBeam`): the solarBeamWithTrees tutorial runs and matches
  OpenFOAM v1912, including its quirk that only the first band's gas
  absorbs.
- `variableHeatTransfer` and `tabulatedHeatTransfer` (interRegion heat
  transfer between overlapping regions) in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam`: a Nusselt correlation of the neighbour fluid's
  flow, or a 2-D table of the two regions' velocities, recomputed every
  time step. Validated against OpenFOAM v1912.
- `interRegionExplicitPorositySource` in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam` (DarcyForchheimer): the porous region's resistance
  applied to the flow of the region around it, as in OpenFOAM v1912
  (including its zone of face-neighbour cells). The heatExchanger tutorial
  now runs complete and matches v1912.
- Lagrangian particle tracking on the GPU (OpenFOAM's barycentric tet
  tracking) and icoUncoupledKinematicParcelFoam cases
  (`velaIcoUncoupledKinematicParcel`, or `vela` with `application
  icoUncoupledKinematicParcelFoam`): a kinematic cloud with manual
  injection, sphere drag, gravity, cell and cellPoint interpolation, wall
  rebound, stick and escape, and restarts from OpenFOAM's cloud files.
  Validated parcel by parcel against OpenFOAM v1912 on the hopper tutorial
  without collisions (new gate `tests/lagrangian/kinematic_validation.sh`).
- Particle collisions (`collisionModel pairCollision`: soft-sphere
  `pairSpringSliderDashpot` between parcels, `wallLocalSpringSliderDashpot`
  at walls, move-collide sub-cycles, collision records kept and restarted),
  so the hopper tutorials run as they are. Matches OpenFOAM v1912 to
  round-off for the first 0.02 s and stays within OpenFOAM's own scatter
  after that, when the granular flow turns chaotic (new gate
  `tests/lagrangian/collision_validation.sh`).
- DPMFoam cases (`velaDPM`, or `vela` with `application DPMFoam`): a
  coupled kinematic cloud in a laminar incompressible continuous phase,
  with the parcels' volume fraction in the carrier equations and two-way
  momentum coupling; with `localInteraction` patch interactions, the
  dense-suspension drag models (`WenYuDrag`, `ErgunWenYuDrag`,
  `PlessisMasliyahDrag`), the `wallSpringSliderDashpot` wall model,
  cellPoint interpolation on meshes with symmetry patches and the
  `interstitialInletVelocity` condition. Matches OpenFOAM v1912 on the
  Goldschmidt tutorial (new gate `tests/lagrangian/dpm_validation.sh`).
- MPPICFoam cases (`velaMPPIC`, or `vela` with `application MPPICFoam`):
  DPMFoam with an MPPIC cloud: `basic` and `dual` averaging, `explicit`
  and `implicit` packing (`HarrisCrighton` stress, correction limiting),
  `relaxation` damping and `stochastic` isotropy drawing OpenFOAM's random
  numbers. Matches OpenFOAM v1912 on the Goldschmidt tutorial (exact for
  the first steps, then statistically) and the column tutorial (exact for
  1250 steps) (new gate `tests/lagrangian/mppic_validation.sh`).
- Fields are named by their file, as OpenFOAM does, not by the header's
  `object` entry (the MPPICFoam column tutorial's `0/U.air` says
  `object U`).
- Particle injection: any number of injectors, `patchInjection` (random
  points on a patch), `normal` size distributions, and the
  `cellValueSourceCorrection` option of coupled clouds. Matches OpenFOAM
  v1912 exactly on the MPPICFoam column tutorial with two patch injectors
  added (in `tests/lagrangian/mppic_validation.sh`).
- DPMFoam and MPPICFoam cases with a turbulent continuous phase
  (`turbulenceProperties.<phase>`, RAS or LES, as OpenFOAM's phase model:
  `k.air`, `nut.air`, alpha-weighted equations). Validated against
  OpenFOAM v1912 with a kEqn LES carrier on the column with patch
  injectors.
- `vela mapFields <source> -consistent`: OpenFOAM's mapFields utility
  without OpenFOAM installed (mapNearest, interpolate,
  cellPointInterpolate). Mapped fields match OpenFOAM v1912 on graded,
  larger, 3D and pitzDaily meshes (tests/utilities/openfoam_validation.sh,
  section map).
- `vela mergeMeshes`: OpenFOAM's mergeMeshes (appends one case's mesh to another's, patches and zones merged by name), identical to OpenFOAM v1912 on the gate cases and the tutorial calls.
- Mesh-motion diffusivities `inverseFaceDistance`, `inversePointDistance`,
  `motionDirectional` (with `velocityLaplacian`) and `file`, matching
  OpenFOAM v1912 on an irregular 3-D mesh, including its face-cell and
  point-edge wave distances, which are not always the exact nearest
  distance.
- MRF zones on moving meshes in `pimpleFoam` and `rhoPimpleFoam`: the zone fluxes and rotating walls follow the moved faces, matching OpenFOAM v1912.
- Compressible flow with the Reynolds-stress models `LRR` and `SSG` and the LES models `dynamicKEqn` and `dynamicLagrangian` (rho-weighted equations and OpenFOAM's `divDevRhoReff` momentum stress), validated against OpenFOAM v1912 on the rhoPimpleFoam cavity. v1912's compressible `DeardorffDiffStress` stops with a dimension error, so Vela refuses it.
- `buoyantKEpsilon` with the compressible and buoyant solvers, validated against OpenFOAM v1912 on the buoyantPimpleFoam hotRoom case with a must-fail control.
- RAS models of OpenFOAM v1912's incompressible library: `LamBremhorstKE` and `LienLeschziner` (wall-damped low-Reynolds k-epsilon), `ShihQuadraticKE` and `LienCubicKE` (nonlinear eddy viscosity, adding `div(nonlinearStress)` to the momentum equation), `qZeta` and the `kkLOmega` transition model, each validated against OpenFOAM v1912 on pitzDaily with a must-fail control. Vela now has every incompressible RAS and LES model of OpenFOAM v1912.
- The `laplace` LES test filter for `dynamicKEqn` and `dynamicLagrangian`, validated against OpenFOAM v1912 on the pisoFoam LES pitzDaily case (fields agree to about 1e-10).
- reactingTwoPhaseEulerFoam cases: multi-component gas phases
  (`multiComponentPhaseModel`, sutherland/janaf/perfectGas species) with
  their mass fraction equations, and interface-composition phase change
  (`interfaceCompositionPhaseChangeTwoPhaseSystem`): the `saturated`
  composition with `ArdenBuck`, `Antoine`, `AntoineExtended` and `constant`
  vapour pressures, `spherical` and `Frossling` mass transfer and the
  Newton-corrected interface temperature, validated against OpenFOAM v1912
  on bubbleColumnEvaporating variants.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases: lift
  (`constantCoefficient`, `Tomiyama`, `LegendreMagnaudet`, `Moraga`,
  `wallDamped`) and wall lubrication (`Antal`, `Frank`, `Tomiyama`) forces,
  including v1912's pair-orientation sign rule, and interface compression
  (`cAlpha` > 0) in N-phase cases.
- reactingTwoPhaseEulerFoam cases: thermal phase change
  (`thermalPhaseChangeTwoPhaseSystem`): two-resistance heat transfer
  (`heatTransfer.<phase>` tables with `RanzMarshall`, `spherical` and
  `constantNu`), `constant` and `Antoine` saturation models, and the
  interfacial mass transfer `iDmdt` in the energy, momentum and pressure
  equations, validated against OpenFOAM v1912 on a steamInjection variant.
- reactingTwoPhaseEulerFoam cases: `sensibleEnthalpy` phases with `dpdt`,
  and the `hRefConst` and `eRefConst` thermodynamics.
- reactingTwoPhaseEulerFoam cases: phase turbulence with the RAS `kEpsilon`
  and `mixtureKEpsilon` and the LES `Smagorinsky`, `SmagorinskyZhang`,
  `continuousGasKEqn` and `NicenoKEqn` models, with the turbulent thermal
  diffusivity `alphat` (`compressible::alphatWallFunction` walls) in the
  phase energy equations, validated against OpenFOAM v1912 on the RAS and
  LES bubbleColumn tutorials.
- reactingTwoPhaseEulerFoam cases: turbulent dispersion (`constantCoefficient`,
  `LopezDeBertodano`, `Burns`, `Gosman`), with v1912's pair orientation.
- `reactingMultiphaseEulerFoam` cases with any number of phases: pairwise
  blended drag, virtual mass and heat transfer, surface tension, MRF zones
  and `pressureWorkAlphaLimit`, validated against OpenFOAM v1912 on a
  three-phase bubble column (with and without MRF) and the four-phase
  mixerVessel2D tutorial.
- Two-phase `reactingMultiphaseEulerFoam` cases (`basicMultiphaseSystem`,
  pure laminar phases): per-phase MULES fraction transport with `limitSum`,
  v1912's explicit-drag pressure corrector without partial elimination, the
  phase/mixture Courant number, and the `prghTotalPressure` boundary
  condition. Validated against OpenFOAM v1912 on the laminar bubbleColumn
  tutorial in `tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh`.
- `vela refineMesh`: OpenFOAM's refineMesh (directional splitting of a cellSet with topological or geometric cuts, zones, refinedCells set and cellMap), identical to OpenFOAM v1912 on the gate cases and the tutorial calls; hexRef8 three-direction refinement is refused.
- `vela renumberMesh`: OpenFOAM's renumberMesh with its default Cuthill-McKee method (cells, faces, zones, sets, cellLevel and the start time's fields), identical to OpenFOAM v1912 on the gate cases and the tutorial calls.
- Rigid bodies on joints: `motionSolver rigidBodyMotion` (OpenFOAM's rigidBodyMeshMotion) in pimpleFoam and interFoam, for one body on a chain of joints (Px, Py, Pz, Pa, Rx, Ry, Rz, Ra, Pxyz, Rxyz, Ryxz, Rzyx), cuboid, sphere and rigidBody bodies, the Newmark, symplectic and Crank-Nicolson integrators, the linearSpring, linearDamper, linearAxialAngularSpring and sphericalAngularDamper restraints and restarts from `uniform/rigidBodyMotionState`. Validated against OpenFOAM v1912 (the floatingObject tutorial's default setup and pimpleFoam probes).
- `vela setAlphaField`: OpenFOAM's setAlphaField (plane, sphere, cylinder and sine-wave volume fractions with cut-cell volumes and boundary area fractions), matching OpenFOAM v1912 to round-off on the gate cases and every tutorial call.
- `shallowWaterFoam`: inviscid shallow-water equations with rotation (depth `h`, momentum `hU`, bed `h0`), validated against OpenFOAM v1912 on the squareBump tutorial (1e-14).
- Rigid bodies moved by the flow: `motionSolver sixDoFRigidBodyMotion` (OpenFOAM's sixDoFRigidBodyMotion) in pimpleFoam and interFoam, with the Newmark, symplectic and Crank-Nicolson integrators, line and axis constraints, the linearSpring, linearDamper, linearAxialAngularSpring, sphericalAngularSpring and sphericalAngularDamper restraints, `moveMeshOuterCorrectors` and restarts from `uniform/sixDoFRigidBodyMotionState`. Validated against OpenFOAM v1912 (floatingObject tutorial and pimpleFoam probes).
- `solidificationMeltingSource` fvOption (melting and solidification with
  latent heat, Carman-Kozeny drag and Boussinesq buoyancy) for the
  compressible and multi-region solvers, matching OpenFOAM v1912.
- `vela splitMeshRegions -cellZones|-cellZonesOnly -overwrite`: OpenFOAM's splitMeshRegions (one region per cell zone with mappedWall interfaces and mapped fields), identical to OpenFOAM v1912 on all 13 tutorial runs that use it.
- `vela subsetMesh`: OpenFOAM's subsetMesh (keep the cells of a cellSet with their volume fields, zones and sets), identical to OpenFOAM v1912 on all 20 tutorial runs that use it.
- `vela surfaceFeatureExtract`: OpenFOAM's surfaceFeatureExtract (extractFromSurface on STL and OBJ surfaces, subsets, trimming, baffles, writeObj), writing `.eMesh` and `.extendedFeatureEdgeMesh` files byte-identical to OpenFOAM v1912 on the gate cases and the tutorial surfaces.
- `thermoFoam` cases: energy transport and thermodynamics on a frozen flow
  field (SIMPLE or PIMPLE, `h` or `e`, turbulence with stored `alphat`,
  radiation and fvOptions), matching OpenFOAM v1912 to ~1e-13.
- `vela topoSet`: OpenFOAM's topoSet (cell, face, point sets and zones,
  every action, point and zone sources, regionToCell). Sets and zones match
  OpenFOAM v1912 on two pitzDaily dictionaries and 12 tutorial
  topoSetDicts (tests/utilities/openfoam_validation.sh, section topoSet).
- `vela transformPoints`: OpenFOAM's transformPoints (translate, rotate by vectors, axis and angle or roll/pitch/yaw, scale, about an origin; `-rotateFields` rotates volume and surface fields), identical to OpenFOAM v1912 on the gate cases and the tutorial meshes.

### Fixed

- `vela blockMesh` merges blocks collapsed by two distinct vertices at the same place (pipeCyclic's wedge) and orders prism faces as OpenFOAM does.
- Laplacian mesh motion: the cell-motion boundary values on faces that are
  not parallelograms are now the face-centre interpolation of the point
  values, as in OpenFOAM v1912, not the plain point average (the motion
  differed by up to 5e-4 relative on skewed boundary faces).
- chtMultiRegionFoam: fluid regions with a multi-component mixture no longer silently skip the species equations, and coupled walls use the mixture's conductivity at each face instead of a fixed single-specie value.
- Chemistry file paths starting with `$FOAM_CASE` are expanded (multi-region tutorials use them).
- rhoPimpleFoam, rhoReactingFoam and the buoyant solvers: the ddtCorr flux correction is now zero on cyclicAMI faces, as OpenFOAM's.
- Compressible and buoyant transient solvers write `dpdt` with the fields and read it on a restart, as OpenFOAM does; restarts used to start from dp/dt = 0.
- Written meshes and fields follow OpenFOAM's layout more closely: boundary
  entries in OpenFOAM's order (nFaces and startFace before the patch
  type's own entries), points with at least 10 significant digits,
  `oriented` before internalField, and one-face patch values written as
  `uniform`.
- Case files: `$....name` (three or more levels up, as in the
  TJunctionArrheniusBirdCarreauTransport tutorial) now resolves like
  OpenFOAM, and a dictionary variable inside a list of dictionaries
  (`( plane1 { ${_plane} ... } )`, squareBend's sampling) expands to its
  entries instead of failing.
- The neighbour file of a mesh without internal faces is written as
  OpenFOAM writes it (the size alone), and lists written that way are read.
- Coupled temperature walls with `thicknessLayers`: the reference value is
  now the neighbour's wall temperature, as v1912 (it was the neighbour's
  cell temperature).
- solarLoad shading: faces are split into triangles from their largest
  internal angle as OpenFOAM does (the shorter-diagonal rule disagreed on
  some warped quads).
- Multi-component mixtures divide the mass fractions by their sum at start-up, as OpenFOAM's multiComponentMixture (fixedValue- and mixed-type boundary values are left as read).
- Dictionaries: `#include "./file"` is read from the working directory and `# include` (a space after `#`) is accepted, as in OpenFOAM.
- Zone files are written in OpenFOAM's exact layout (padded keywords,
  `N{v}` for uniform lists, `0()` / `0` for empty ones), binary zone files
  with empty zones are read, and face sets whose header says binary but
  whose labels are text (as OpenFOAM's topoSet writes them) are read.
- `probes` write the time value at `writePrecision` and probe locations at full double precision, as OpenFOAM does (they used the time name and at most 15 digits), and `fieldMinMax` with `location false` names its columns `min(U)`/`max(U)` as OpenFOAM, not `min(mag(U))`.
- Euler-Euler solvers: the second phase fraction's `inletOutlet` boundary
  values are now set from the first phase's as OpenFOAM does before the
  condition has seen a flux; previously they kept the file value, which
  changed the outlet pressure of `prghPressure` outlets when the initial
  file value differed from the cells.
- Crank-Nicolson `ddt` terms with several PIMPLE outer correctors: the previous time derivative is now advanced on every assembly of the equation, as v1912 does, not once per time step (pimpleFoam cavity with three outer correctors now matches v1912 to 1e-12; it differed by 5e-4).
- solarLoad: sunlight absorbed by walls whose `qr` is not coupled
  (`wallCoupled false`, the default, and non-wall patches) now heats the
  cells next to them, as OpenFOAM's `Ru` energy source; it was dropped, so
  temperatures stayed too low. The solar gate gains a case that compares
  the flow (finUncoupled: T 5e-10 against v1912).
- solarLoad shading: a ray towards the sun that crosses an opaque wall
  exactly through an edge shared by two of its triangles is now blocked
  (round-off made both triangles miss it, lighting faces v1912 shades).
- `fixedFluxPressure` patches keep their previous values between `constrainPressure` and the pressure solve, as in OpenFOAM v1912 (only the gradient changes there). The stale values enter the non-orthogonal correction of the pressure laplacian, so on non-orthogonal meshes the incompressible, `p_rgh` (interFoam family, Boussinesq), compressible and buoyant solvers now follow v1912: a refined hotRoom with buoyantPimpleFoam moved from 6e-3 to 1e-8 of v1912. New validation cases hotRoomPimpleRefined and hotRoomCompressibleRefined.

### Performance

- Automatic CUDA graphs on small meshes now also replay launch sequences whose kernel arguments changed since the graph was recorded (per-step values, temporaries at other addresses), by updating the changed kernel nodes in place. On the CPU-backend dry run of the twoPhaseEulerFoam bubbleColumn tutorial, kernels launched one by one per time step fell from about 1,900 to about 300; results are bit-identical.
- Chemistry on GPUs integrates up to an eighth of the GPU's memory worth of
  cells per launch (at most 4 GB) instead of 256 MB. With GRI-Mech 3.0 that
  meant fewer than 5000 cells at a time, which left most of a large GPU idle
  on bigger meshes.

## [0.3.0] - 2026-12-07

### Highlights

This release takes VelaCFD from incompressible flow to most of OpenFOAM
v1912's solver families. Each item is checked against OpenFOAM v1912 on its
tutorials, and the details are in the sections below and in `docs/`.

- **Solvers:** 42 OpenFOAM applications through `vela`. Incompressible
  (porousSimpleFoam, SRF, adjointShapeOptimizationFoam, nonNewtonianIcoFoam,
  scalarTransportFoam, potentialFoam, laplacianFoam, financialFoam), solid
  stress (solidDisplacementFoam, solidEquilibriumDisplacementFoam) and
  overset (overPimpleDyMFoam, overSimpleFoam).
- **Turbulence:** the RAS family (k-epsilon and k-omega variants, SST
  SAS/LM, Spalart-Allmaras, v2f, low-Reynolds, Reynolds-stress LRR/SSG),
  LES (Smagorinsky, WALE, kEqn, dynamic models) and DES/DDES/IDDES, with
  compressible and multiphase support.
- **Compressible:** rhoSimpleFoam, rhoPimpleFoam (with local time stepping
  and Crank-Nicolson), rhoCentralFoam, sonicFoam and rhoPorousSimpleFoam.
- **Multiphase:** interFoam (turbulence, contact angles, LTS),
  compressibleInterFoam, interPhaseChangeFoam,
  interCondensatingEvaporatingFoam, multiphaseInterFoam, driftFluxFoam,
  twoLiquidMixingFoam, and Euler-Euler (twoPhaseEulerFoam,
  multiphaseEulerFoam, reactingTwoPhaseEulerFoam).
- **Heat transfer:** buoyant Boussinesq and compressible solvers, multi-region
  conjugate heat transfer, radiation (P1, fvDOM, viewFactor, solarLoad),
  thermal baffles and externalCoupled.
- **Combustion:** reactingFoam and rhoReactingFoam with finite-rate chemistry
  (PaSR, EDC), and premixed XiFoam and XiDyMFoam.
- **Moving meshes:** solid-body and Laplacian mesh motion, multi-motion
  zones, adaptive refinement (dynamicRefineFvMesh), and moving meshes in
  interFoam and rhoPimpleFoam.
- **Patches:** cyclic (translational and rotational), cyclicAMI,
  cyclicACMI, cyclicPeriodicAMI, and mapped patches.
- **Multi-GPU:** decomposed runs with `mpirun -np N vela -parallel`,
  device-resident with NCCL, and a gathered GAMG coarse solve.
- **Function objects:** dozens more (sets, surfaces, streamLine, vtkWrite,
  ensightWrite, fieldAverage, probes, ...), plus `vela -postProcess` on
  existing results.
- **Utilities and sources:** fvOptions and MRF, coded boundary conditions
  and sources, and `vela setFields`.
- **Performance:** device-side PCG, PBiCGStab and GAMG loops, automatic CUDA
  graphs, and multicolour Gauss-Seidel. On an A100, VelaCFD ties or beats
  the GPU solver brae on most benchmark cases.

### Added

- viewFactor (surface-to-surface) radiation in the buoyant solvers and CHT
  fluid regions, from the view factors of OpenFOAM's `faceAgglomerate` and
  `viewFactorsGen` (with v1912's row smoothing), grey walls with
  `lookup` or `solidAbsorption` emissivities, and
  `compressible::turbulentTemperatureRadCoupledMixed` coupled walls (`qr`,
  `qrNbr`); `opaqueSolid` radiation in solid regions is accepted.
  Validated against OpenFOAM v1912 on the multiRegionHeaterRadiation
  tutorial (`qr` on the walls included).

- `reactingFoam` cases with the chemistry switched off: multi-species
  compressible flow (`hePsiThermo` with `multiComponentMixture` or
  `reactingMixture`, janaf thermo, Sutherland transport, perfect gas), one
  equation per specie but the inert one, the multivariate convection scheme
  `div(phi,Yi_h)` shared by the species and the energy, and reactingFoam's
  pressure corrector (`fvm::ddt(psi, p)`, `flux(rho*HbyA)`). Laminar, RAS and
  LES. Validated against OpenFOAM v1912 on counterFlowFlame2D (upwind
  species to 1e-8 with adjustTimeStep, limitedLinear to 1e-5).
  Finite-rate chemistry is refused by name until it lands.

- Anisotropic solids in multi-region cases (`heSolidThermo` with transport
  `constAnIso`, `kappa` along the axes of a cartesian `coordinateSystem`):
  tensor diffusion in the solid's energy equation, `|kappa|` in the coupled
  condition and `maxDi`, as v1912. Validated against OpenFOAM v1912 (steady,
  adaptive transient and decomposed) in `tests/cht/cht_validation.sh`.
- `compressible::thermalBaffle1D<hConstSolidThermoPhysics>` temperature
  baffles (thin conducting sheets with a heat flux `qs`) in the compressible
  and buoyant solvers and CHT fluid regions; `libs (thermalBaffleModels)` is
  accepted. Validated against OpenFOAM v1912 on the circuitBoardCooling
  tutorial's 1D baffle.
- fvDOM radiation (discrete ordinates) in `buoyantSimpleFoam`,
  `buoyantPimpleFoam` and CHT fluid regions: 3-D and x-y 2-D ray sets,
  `greyDiffusiveRadiation` walls with reflection, emission `E`, ray
  relaxation and v1912's per-ray convergence, writing `G`, `qr`, `qin` and
  the ray fields. Validated against OpenFOAM v1912 on the
  hotRadiationRoomFvDOM and thermocoupleTestCase tutorials (also restarted
  and on a 2-D mesh), a grey-wall variant and a CHT fluid region.
- `porousSimpleFoam` pressure-implicit porosity (`SIMPLE/nUCorrectors` >
  0): the zones' resistance tensor in the momentum diagonal, U updated as
  inv(TU) & (H - grad(p)) without a momentum solve, and an anisotropic
  pressure laplacian. Validated against OpenFOAM v1912 on the angledDuct
  implicit tutorial (1e-11).
- `solidEquilibriumDisplacementFoam` cases: steady linear-elastic
  displacement through a `Dcorr` correction with `accelerationFactor`.
  Validated against OpenFOAM v1912 on beamEndLoad (linear interpolation) and
  a nu 0.3 variant (~1e-13); `Gauss cubic` is refused by name.
- `solidDisplacementFoam` cases: linear-elastic displacement with plane
  stress or strain, thermal stress, `compactNormalStress` yes or no,
  `d2dt2` steadyState or Euler and `tractionDisplacement` patches, writing
  `sigma` and `sigmaEq`. Validated against OpenFOAM v1912 on the plateHole
  tutorial and six variants (~1e-13) in
  `tests/stressAnalysis/openfoam_validation.sh`.
- P1 thermal radiation in `buoyantSimpleFoam`, `buoyantPimpleFoam` and the
  fluid regions of `chtMultiRegion(Simple)Foam` cases
  (`constant/radiationProperties` with `constantAbsorptionEmission`,
  `solverFreq`, `MarshakRadiation` and `MarshakRadiationFixedTemperature`
  walls with emissivities from `boundaryRadiationProperties`; `G`, `qr`
  and `a` written); `wallHeatFlux` subtracts `qr`. Validated against
  OpenFOAM v1912 on the hotRadiationRoom tutorial (G to 4e-12) and a P1
  hotRoom (transient, emission, fixed-temperature ceiling) in
  `tests/heatTransfer/openfoam_validation.sh`, and a P1 fluid region in
  `tests/cht/cht_validation.sh`. Other radiation models and radiation in
  solid regions are refused by name.
- Decomposed (`-parallel`) `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam` runs (`decomposePar -allRegions`): solid regions
  with processor patches, coupled temperature patches that sample the
  neighbour region across processors. Validated against OpenFOAM v1912's
  decomposed runs on solid-only cases (2 and 3 processors), the hotRoom
  air as a fluid region on 4 and the multiRegionHeater tutorial on 2.
- `constantHeatTransfer` fvOptions in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam` cases: heat exchanged between the cells of two
  regions (solid or fluid) that overlap in space, mapped with exact
  cell-volume weights (`interpolationMethod cellVolumeWeight`), explicit
  or `semiImplicit`. Validated against OpenFOAM v1912 on overlapping solids
  (steady and transient, ~1e-13) and a solid block inside a fluid region
  (~4e-9) in `tests/cht/cht_validation.sh`.
- rhoPimpleFoam on moving meshes (`dynamicMotionSolverFvMesh`: solidBody,
  displacementLaplacian, velocityComponentLaplacian): face momentum
  `rhoUf`, the compressible `correctPhi` (psi ddt(pcorr) with the
  divergence of the absolute flux before the move), old cell volumes in
  every time derivative, absolute fluxes in `div(phiv,p)`, `dpdt` and the
  turbulence models' `divU`, `moveMeshOuterCorrectors`. Validated against
  OpenFOAM v1912 on six moving cavities (receding wall with h, e, outer
  moves, no correctPhi, k-omega SST; solid-body rotation; ~2e-9).

- interFoam on moving meshes (`dynamicMotionSolverFvMesh` with solidBody,
  displacementLaplacian or velocityComponentLaplacian motion, including
  `correctPhi` with the stored rAU, MULES on changing cell volumes, and
  turbulence models), validated against OpenFOAM v1912 on a shaken closed
  tank and a stretched open tank, laminar and kEpsilon (about 2e-8), and on
  the sloshingTank2D and testTubeMixer tutorials. Alpha sub-cycling works
  on moving meshes.
- Solid-body motion functions `oscillatingRotatingMotion`, `SDA` and
  `multiMotion`.
- The Laplacian mesh-motion solvers through translational cyclic patches
  (and the inverseVolume diffusivity across them) and in decomposed runs,
  validated against OpenFOAM v1912 on a periodic deforming channel and on
  the deforming channel decomposed over 2 and 4 processes (about 1e-11).
- `moveMeshOuterCorrectors` with the Laplacian mesh-motion solvers and
  `frozenPointsZone` for `displacementLaplacian`, validated against
  OpenFOAM v1912 on the movingCone tutorial (fields agree to about 7e-9).
- LES model `dynamicKEqn` (dynamic one-equation model with locally computed
  Ck and Ce) and the `simple` LES filter over scalar, vector and symmTensor
  fields, validated against OpenFOAM v1912 on the pisoFoam LES pitzDaily
  tutorial (fields agree to about 3e-10). Adds a `SymmTensor` type with
  OpenFOAM's summation order.
- LES model `dynamicLagrangian` (Lagrangian-averaged dynamic Smagorinsky,
  with transported flm and fmm), validated against OpenFOAM v1912 on the
  pisoFoam LES pitzDaily case.
- `VELA_PCG_GAMG=1`, an opt-in switch that runs every PCG solver entry
  on systems of at least 20000 cells (`VELA_PCG_GAMG_MIN_CELLS`) with a
  GAMG preconditioner (one V-cycle) in place of DIC, FDIC, diagonal or
  none. Off by default. damBreak at 907k cells on an A100: 32 ms per step
  instead of 68 (91 mean, from DIC solves that hit maxIter).
- `krylovAcceleration yes;` (or `VELA_KRYLOV_ACCELERATION=1`), an opt-in
  VelaCFD extension for GAMG solver entries: symmetric matrices are solved
  with PCG preconditioned by GAMG, which needs several times fewer
  V-cycles where the multicolour smoother converges slowly. Off by
  default; results then match OpenFOAM's GAMG as before.
- `rotatingWallVelocity` boundary condition (validated against OpenFOAM
  v1912 on a static mixer with k-epsilon).
- Moving meshes in `pimpleFoam` cases: `dynamicMotionSolverFvMesh` with
  the `solidBody` motion solver (`rotatingMotion`, `linearMotion`,
  `oscillatingLinearMotion`; a `cellZone` or the whole mesh), with mesh
  fluxes, `correctPhi`, `moveMeshOuterCorrectors`, `movingWallVelocity`
  walls and `cyclicAMI` weights recomputed every step, and the k-epsilon,
  k-omega and k-omega SST models with their wall distances following the
  mesh. Validated against OpenFOAM v1912 on mixerVesselAMI2D, laminar and
  with kOmegaSST (to 1e-10).
- `velocityComponentLaplacian` mesh motion in `pimpleFoam` cases (uniform
  or directional diffusivity, `pointMotionU<x>` fixed and slip patches, the
  wedge and planar 2-D point correction), validated against OpenFOAM v1912
  on movingCone (to 3e-9). `Uf` is now written on moving meshes.
- `displacementLaplacian` mesh motion in `pimpleFoam` cases (uniform,
  directional and inverseDistance diffusivity; fixed, slip, wedge,
  symmetryPlane and empty point constraints), validated against OpenFOAM
  v1912 on movingCone with inverseDistance (to 5e-9).
- Mesh-motion diffusivities `inverseVolume`, `quadratic` and `exponential`
  (around any other diffusivity), validated against OpenFOAM v1912 on
  movingCone (to 5e-9).
- Every turbulence model on moving meshes: the wall distances, the LES
  filter widths and the simple LES filter follow the mesh, and divU uses
  the absolute flux (dynamicKEqn too). Validated against OpenFOAM v1912 on
  a deforming channel with 25 RAS, LES and DES models (to 1e-8).
- Solid-body moving meshes in decomposed (multi-process, multi-GPU)
  `pimpleFoam` runs: processor patches and split `cyclicAMI` weights are
  rebuilt after each move. Validated against OpenFOAM v1912's decomposed
  runs on mixerVesselAMI2D (2 and 4 processes, 1e-11) and a translated
  movingCone (2 and 3, 2e-8). A `solidBody` motion without `cellZone`
  moves the whole mesh, as in OpenFOAM.
- Restarting moving-mesh `pimpleFoam` runs (solidBody and the Laplacian
  solvers) from a written time: points, `Uf` and the motion fields are
  read back. Validated against v1912 restarts of movingCone (both Laplacian
  solvers, to 5e-9) and mixerVesselAMI2D (to 1e-11).

- Turbulence (RAS and LES) in `compressibleInterFoam` cases: one
  compressible model on the mixture density, viscosity and `rhoPhi`, with
  `alphat` in the temperature equation; and in `multiphaseInterFoam` cases,
  on the mixture viscosity. Validated with kEpsilon against OpenFOAM v1912
  (depthCharge2DRAS and damBreak4phaseRAS, ~4e-9).
- `sampleMode nearestPatchFace` for `mappedPatch`/`mappedWall` patches and
  the `mapped` condition: each face samples the boundary value of the
  nearest face of `samplePatch`, also across processors. Validated against
  OpenFOAM v1912 on pitzDailyMapped with the inlet sampling the outlet
  (serial and on 10 processors).
- `sampleMode nearestFace` for mapped patches: the nearest face of the
  cell with the nearest centre, sampling a patch face's boundary value or
  zero on an internal face, as OpenFOAM does. Validated against OpenFOAM
  v1912 on pitzDailyMapped with nonuniform offsets (serial and on 10
  processors).
- `cyclicPeriodicAMI` patches: an AMI pair whose neighbour side is repeated
  by the translation of a `periodicPatch` cyclic until every face is
  covered. Validated against OpenFOAM v1912 on oscillatingInletPeriodicAMI2D
  with a static, offset inlet block (k-epsilon, 20 steps, to 1e-9).
- Local time stepping now also refuses `cyclicACMI` and
  `cyclicPeriodicAMI` patches (as it does `cyclic` and `cyclicAMI`).
- `porousSimpleFoam` with pressure-explicit porosity zones
  (`constant/porosityProperties`), validated against v1912 on the
  angledDuct tutorial.
- `nonNewtonianIcoFoam` (any `transportModel` viscosity), validated against
  v1912 on the offsetCylinder tutorial. `icoFoam` now runs its own
  momentum equation (`-laplacian(nu, U)` without pimpleFoam's
  `dev2` term) and matches v1912 on skewed meshes too.
- `scalarTransportFoam` and `potentialFoam` (with `-writephi`, `-writePhi`,
  `-writep`, `-initialiseUBCs`, `-withFunctionObjects` and `-pName`) run
  through `vela`, validated against v1912. The Debian v1912 build gets the
  reconstructed potential-flow `U` on skewed cells and the `-writep`
  pressure wrong (an aliasing defect in its symmetric-tensor product); an
  independent check (tests/solvers/potential_check.py) covers those fields.
- `cyclicACMI` patches (partly overlapping AMI pairs whose uncovered part
  is a wall patch), with OpenFOAM v1912's area masks, weighted wall
  functions on the non-overlap patch and decomposed runs that keep each
  pair on one processor. Validated against OpenFOAM v1912 on
  oscillatingInletACMI2D with a static mesh (laminar and k-epsilon, 20
  steps, to 1e-9).
- `multiphaseInterFoam` cases (laminar): any number of immiscible
  phases with VOF interfaces, explicit MULES with pairwise compression and
  `limitSum`, a surface tension for each pair (`sigmas`) and
  `alphaContactAngle` walls. Validated against OpenFOAM v1912 on
  damBreak4phase (six variants, ~2e-10) in
  `tests/multiphase/multiphase_openfoam_validation.sh`.
- `interPhaseChangeFoam` cases: a liquid and its vapour with a VOF
  interface and cavitation mass transfer (`Kunz`, `Merkle`,
  `SchnerrSauer`) in the phase fraction and `p_rgh` equations, following
  v1912 (including its frozen mixture viscosity). Validated against
  OpenFOAM v1912 on eight boiling-tank variants in
  `tests/multiphase/phase_change_openfoam_validation.sh` (alpha to 1e-11,
  other fields to ~1e-8, Merkle 2e-6).
- `compressibleInterFoam` cases (laminar): two compressible,
  non-isothermal, immiscible phases with a VOF interface, each with its own
  `heRhoThermo` (`constant/thermophysicalProperties.<phase>`), the alpha
  compressibility sources, a temperature equation and the compressible
  `p_rgh` equation. New liquid equations of state `perfectFluid` and
  `rPolynomial`. Validated against OpenFOAM v1912 on depthCharge2D (five
  variants) and depthCharge3D in
  `tests/multiphase/compressible_openfoam_validation.sh` (~2e-10 after one
  step, 1e-6 or better after 20).
- `buoyantSimpleFoam` and `buoyantPimpleFoam` cases (compressible buoyant
  flow on `p_rgh = p - rho g.h`, with the thermophysical models,
  turbulence and fvOptions of the rho solvers). Validated against OpenFOAM
  v1912 on buoyantCavity (~4e-7) and hotRoom (~2e-8, and ~4e-7 with outer
  correctors and RAS) in `tests/heatTransfer/openfoam_validation.sh`. The
  pressure, density and energy steps are public `BuoyantSolver` and
  `CompressibleSolver` members so a multi-region solver can reuse them.
- `buoyantBoussinesqSimpleFoam` and `buoyantBoussinesqPimpleFoam` cases
  (buoyant incompressible flow with temperature, kinematic density
  `rhok = 1 - beta (T - TRef)`, `p_rgh`), with RAS/LES turbulence and the
  incompressible `alphatJayatillekeWallFunction`. Validated against
  OpenFOAM v1912 on the hotRoom (both solvers) and BenardCells tutorials
  (1e-12 to 7e-10) in `tests/heatTransfer/openfoam_validation.sh`. The
  p_rgh building blocks are now shared with `interFoam` (`p_rgh.cpp`).
- The v1912 squareBend tutorial's function objects run as written:
  `surfaces` accepts the dictionary form `surfaces { <name> { ... } }` and
  `surfaceFormat none`, keeps `plane` and `cuttingPlane` surfaces with
  `store true` and trims planes with `bounds`; `surfaceFieldValue` takes
  `regionType functionObjectSurface`, the `uniformity` and
  `weightedUniformity` operations and vector weight fields (|w|, w & Sf);
  new `derivedFields` (rhoU, pTotal) and `pressure` `mode isentropic`.
  Validated against OpenFOAM v1912 to 1.3e-11. Entries named `_<name>`
  (templates for `${_<name>}`) are not reported as unread.
- Crank-Nicolson off-centring of the alpha equation in `interFoam` cases
  (`ddt(alpha) CrankNicolson <psi>`, with an Euler momentum equation),
  validated against OpenFOAM v1912 on damBreak (~8e-8, and ~4e-12 with
  explicit MULES).
- Crank-Nicolson momentum in `interFoam` cases (`ddt(rho,U)` and the
  `ddt(U)` flux correction), with the end-of-step alpha flux when alpha is
  Crank-Nicolson too. Two new damBreak gates against OpenFOAM v1912:
  default `CrankNicolson 0.9` (~1.2e-7) and Crank-Nicolson momentum with
  Euler alpha (~4e-8).
- The GPU test workflow can rent from RunPod (`provider: runpod`).
- Density-based solver `velaRhoCentral`: `vela` runs `rhoCentralFoam`
  cases (Kurganov and Tadmor central schemes, inviscid or laminar with the
  viscous and conductive corrections, adjustable time step, decomposed
  runs). Validated against OpenFOAM v1912 on the shockTube, forwardStep
  (Kurganov, Tadmor, viscous) and obliqueShock tutorials to 1e-14..5e-11,
  with must-fail controls and a determinism gate.
- Fluid regions in `chtMultiRegionSimpleFoam` and `chtMultiRegionFoam`
  cases, on the buoyant solvers (heRhoThermo, turbulence, fvOptions), with
  `kappaMethod fluidThermo` and `thicknessLayers`/`kappaLayers` in the
  coupled temperature condition and the Courant-number time step of
  `setMultiRegionDeltaT`. The multiRegionHeater tutorial matches OpenFOAM
  v1912 to 2e-9 with identical time steps; hotRoom and buoyantCavity as
  fluid regions to 2e-8..4e-7 (`tests/cht/cht_validation.sh`).
- Finite-volume options in the solid regions of `chtMultiRegionSimpleFoam`
  and `chtMultiRegionFoam` cases (`constant/<region>/fvOptions` or
  `system/<region>/fvOptions`): heat sources, `limitTemperature`,
  `fixedTemperatureConstraint`, and `jouleHeatingSource` (electric heating,
  isotropic conductivity from a field file or a Function1 of T). Validated
  against OpenFOAM v1912, including the `jouleHeatingSolid` tutorial, to
  1e-11 with must-fail controls. The energy equation of solid regions is now
  also relaxed in transient runs (`hFinal` factor on the final outer
  corrector), as OpenFOAM does.
- Multi-region conjugate heat transfer, first part: `vela` runs
  `chtMultiRegionSimpleFoam` and `chtMultiRegionFoam` cases whose regions
  are solids (`heSolidThermo` with `constIso`, `hConst`, `rhoConst`),
  coupled through `mappedWall` patches with
  `compressible::turbulentTemperatureCoupledBaffleMixed`, with the
  adjustable time step on the solid diffusion number (`maxDi`). New
  executables `velaChtMultiRegionSimple` and `velaChtMultiRegion`. Validated
  against OpenFOAM v1912 (steady, transient and adaptive cases to 2e-12,
  identical time steps) with must-fail controls and a determinism gate.
  Fluid regions are refused until the buoyant solvers land.
- `rhoCentralFoam` cases with turbulence (every RAS and LES model of the
  compressible solvers: muEff = mu + rho*nut, alphaEff with alphat and its
  wall functions, the model corrected at the end of each step), validated
  against OpenFOAM v1912 on a turbulent forwardStep (kOmegaSST, kEpsilon,
  SpalartAllmaras, LES kEqn; 1e-11..6e-8). As in OpenFOAM, fvOptions there
  act only on the model equations and MRFProperties is not read.
- `compressible::alphatJayatillekeWallFunction` in `rhoSimpleFoam` and
  `rhoPimpleFoam` cases (thermal law of the wall, y+ from the nut wall
  function), validated against OpenFOAM v1912 on a heated cavity (~3e-12 on
  the walls).
- `forces`, `forceCoeffs` and `scalarTransport` function objects in the
  compressible solvers (pressure in Pa with the compressible viscous
  stress; the scalar carried by the mass flux with `ddt(rho, s)` and
  D = alphaD mu + alphaDt rho nut), validated against OpenFOAM v1912 on the
  cavity, laminar and kOmegaSST (~1e-7).
- `CrankNicolson` time derivatives in `rhoPimpleFoam` cases (every term,
  including dpdt, the compressible ddtCorr and the model equations, with
  OpenFOAM v1912's ddt0 update at every use of a term), and per-term
  `ddtSchemes` entries in the compressible solvers; validated against
  OpenFOAM v1912 on the cavity (~1e-9).
- Local time stepping (`localEuler`, rhoPimpleFoam's `setRDeltaT.H` with
  `maxCo`, `maxDeltaT`, `rDeltaTSmoothingCoeff`, `rDeltaTDampingCoeff` and
  the transonic psi flux); validated against OpenFOAM v1912 on the
  angledDuctLTS tutorial (~1e-11).

- `uniformTotalPressure` (total pressure with `p0` a Function1 of time), in
  the incompressible and compressible solvers; validated against OpenFOAM
  v1912 on squareBend with a p0 ramp.
- `flowRateInletVelocity` with `massFlowRate` in `rhoSimpleFoam` and
  `rhoPimpleFoam` cases: the flow rate is divided by the patch sum of the
  density field (`rho` entry, default rho), with a uniform or extrapolated
  profile; validated against OpenFOAM v1912 on squareBend (~2e-8).
- Compressible solvers: `totalPressure` on the pressure (density, psi and
  isentropic forms) and the `rhoConst` and `incompressiblePerfectGas`
  equations of state with `heRhoThermo`, validated against OpenFOAM v1912.
- All RAS and LES models with compressible flow (rhoSimpleFoam,
  rhoPimpleFoam): RNGkEpsilon, realizableKE, LaunderSharmaKE, v2f,
  kEpsilonPhitF, kOmega, kOmegaSSTSAS, kOmegaSSTLM, SpalartAllmaras,
  Smagorinsky, WALE, kEqn and the Spalart-Allmaras and k-omega SST DES
  variants, each validated against OpenFOAM v1912 with a must-fail control.
- fvOptions in `interFoam` cases, applied to the momentum equation in the
  density-weighted form `fvOptions(rho, U)`. Porosity and momentum sources
  match OpenFOAM v1912 to ~4e-8 (two new damBreak gates). MRF stays refused
  in `interFoam` cases: OpenFOAM's own `interFoam` diverges on its MRF
  tutorial, so there is nothing to validate against yet.
- `timeVaryingAlphaContactAngle` and `dynamicAlphaContactAngle` walls in
  `interFoam` cases, validated against OpenFOAM v1912 on capillaryRise
  (~2e-12 and ~4e-12).
- Local time stepping with a turbulence model in `interFoam` cases: the
  model's equations take the per-cell time step (`localEuler` in
  `fvm::ddt`). Validated on the RAS damBreak tutorial (~4e-9).
- Decomposed `interFoam` runs are now validated: damBreak (laminar and RAS)
  and capillaryRise on 3 and 4 processes match OpenFOAM's decomposed
  `interFoam` (~2e-8) and VelaCFD's serial run (~1e-11), in
  `tests/parallel/parallel_validation.sh`.
- Local time stepping (`localEuler`) in `interFoam` cases. The per-cell time
  step comes from the flow and interface Courant numbers, then is smoothed,
  spread, swept and damped as in OpenFOAM. Validated against OpenFOAM v1912
  on damBreak (~5e-8 after 30 steps).
- Turbulence in `interFoam` cases: the incompressible RAS and LES models
  run on the mixture viscosity. Validated against OpenFOAM v1912 on the RAS
  damBreak tutorial with kEpsilon and with kOmegaSST (~1e-8 to 2e-8).
- `constantAlphaContactAngle` walls in `interFoam` cases (with the `none`,
  `gradient`, `zeroGradient` and `alpha` limits), validated against OpenFOAM
  v1912 on the capillaryRise tutorial (~2e-12 after 275 steps, and ~1e-12
  over the first 1000 steps).
- Two-phase volume-of-fluid flow: `interFoam` cases run with `vela`
  (laminar). Alpha transport with interface compression, kept bounded by
  MULES (explicit, or semi-implicit with `MULESCorr`), with alpha
  sub-cycling. Also mixture properties, surface tension (continuum surface
  force) and `p_rgh` with gravity under PISO/PIMPLE, plus `maxAlphaCo`
  time-step control. Validated against OpenFOAM v1912 on damBreak and four
  variants, with must-fail and determinism gates (docs/multiphase.md).
  `totalPressure` now uses `rho` in cases where pressure is in Pa.
- Energy fvOptions for `rhoSimpleFoam`/`rhoPimpleFoam`: `limitTemperature`,
  `fixedTemperatureConstraint`, `buoyancyEnergy` and `viscousDissipation`, validated against
  OpenFOAM v1912 with must-fail controls.
- fvOptions and MRF in `rhoSimpleFoam` and `rhoPimpleFoam` cases: options
  act on the momentum, energy and turbulence equations with OpenFOAM's
  density-weighted forms, MRF zones add `rho Omega x U` and make the mass
  flux relative with the face density; the option fields (`rotorForce`) and
  states (`meanVelocityForce`) are written. Validated against OpenFOAM
  v1912 on six cases, including the `rhoPimpleFoam/RAS/mixerVessel2D`
  tutorial, each with a must-fail control. Coordinate systems accept
  `rotation { type none; }`.
- fvOptions `patchMeanVelocityForce`, `radialActuationDiskSource`,
  `buoyancyForce`, `acousticDampingSource` and
  `tabulatedAccelerationSource`, and the `readFields`
  function object (volume scalar and vector fields, e.g. the `URef` of
  acoustic damping), each validated against OpenFOAM v1912 with a must-fail
  control.
- Reynolds-stress models: RAS `LRR` (with wall reflection) and `SSG`, LES
  `DeardorffDiffStress`. The symmTensor R equation with anisotropic
  diffusivity, epsilonWallFunction, kqRWallFunction, the wall shear stress
  and the div(R) momentum term; validated against OpenFOAM v1912 on steady
  and transient pitzDaily cases and the pisoFoam LES pitzDaily case (fields
  agree to about 1e-9). Limited convection schemes now apply to symmTensor
  fields (limited on the trace, as OpenFOAM).
- Compressible solvers `velaRhoSimple` and `velaRhoPimple`: `vela` runs
  `rhoSimpleFoam` and `rhoPimpleFoam` cases (laminar for now) with
  `hePsiThermo`/`heRhoThermo`, perfect gas, constant or Sutherland
  transport, `hConst`/`eConst`, sensible enthalpy or internal energy, the
  transonic formulation, SIMPLEC and OpenFOAM's pressure limits, validated
  against OpenFOAM v1912 on six cases with must-fail and determinism gates
  (`docs/compressible.md`).
- Compressible RAS: `kEpsilon` and `kOmegaSST` in `rhoSimpleFoam` and
  `rhoPimpleFoam` cases (density-weighted equations, `nu = mu/rho`), with
  `alphat` and `compressible::alphatWallFunction` in the energy equation,
  validated against OpenFOAM v1912 on squareBend (k-epsilon) and the
  compressible cavity (k-omega SST).
- Dictionary keywords with OpenFOAM's case-insensitive `(?i)` regular
  expression prefix.
- Decomposed runs are faster: GAMG gathers its coarse levels onto every
  process once they are small (processor agglomeration,
  `VELA_GAMG_AGGLOMERATE_CELLS`), matrix products overlap the halo
  exchange with computation, and halo values are staged through pinned
  buffers that kernels read and write directly.
- `mappedPatch`/`mappedWall` patches with the `mapped` condition (recycling
  inlets: nearestCell sampling at the face centres plus the offset,
  `setAverage`), also in decomposed runs where the sampled cells are on
  another processor. Validated against OpenFOAM v1912 on pitzDailyMapped
  (kEqn LES), serial and on 10 processors.
- Decomposed runs with cyclics split between processors (`processorCyclic`
  patches, translational and rotational), including wall distance across
  them. Validated on the periodic channel, the cyclic ducts and the
  rotational pipeCyclic sector (k-epsilon on 2 and 4 processors, k-omega
  SST on 4) cut across their cyclics.
- Decomposed runs with `cyclicAMI` pairs split between processors: the
  overlap weights come from both halves gathered on every process, and the
  ghosts are filled by a weighted halo exchange (GAMG coarsening and the
  gathered coarsest solve included). The refined pipeCyclic AMI on 2 and
  3 processors and its k-omega SST variant on 4 match the serial runs to
  1e-11.
- Rotational `cyclic` couplings: vector equations are solved per component
  with the rotated coupling split into an implicit diagonal part and an
  explicit cross-component source, as OpenFOAM does. Validated on the
  pipeCyclic tutorial (swirling inflow, rotational cyclic sides).
- `cyclicAMI` patches (translational and rotational): face-overlap weights
  computed once on the host and AMI patch weights/deltas as in OpenFOAM
  v1912. Validated on pipeCyclic with its original cyclicAMI sides and with
  part of one side refined, so the faces do not match.
- `sets` function object: field values along lines (`uniform`, `face`,
  `midPoint`, `midPointAndFace`) and at point clouds in OpenFOAM's raw
  format, validated against OpenFOAM v1912.
- `surfaces` function object: patch face values in OpenFOAM's raw format
  (`patch` surfaces only for now), validated against OpenFOAM v1912.
- `plane` surfaces (cell cuts, exact for `triangulate false`); `cuttingPlane`
  is written as the cell cut and reported as approximated.
- `cellPoint` interpolation for `sets`, `probes` and `surfaces`
  (`interpolate true` patch surfaces with point values), matching OpenFOAM
  v1912's cell-to-point and in-cell interpolation.
- RAS models `RNGkEpsilon` and `kOmega` (Wilcox 1998), validated against
  OpenFOAM v1912 on pitzDaily (fields agree to about 1e-8 and 5e-8).
- RAS models `LaunderSharmaKE` (low-Reynolds k-epsilon) and `kOmegaSSTSAS`
  (scale-adaptive SST, with the LES delta from its coefficient dictionary),
  validated against OpenFOAM v1912 on pitzDaily.
- `streamLine` function object (raw and vtk), with OpenFOAM v1912's
  tracking steps, validated on the pitzDaily tutorial's streamlines.
- Function objects `CourantNo`, `enstrophy`, `pressure` (static, total and
  their coefficients) and `writeObjects`, validated against OpenFOAM v1912.
- `vela -postProcess` runs the function objects on existing time
  directories (`-time`, `-latestTime`, `-noZero`) without solving, with
  OpenFOAM's file layout.
- VTK output for `sets` (`setFormat vtk`, legacy POLYDATA) and `surfaces`
  (`surfaceFormat vtk`, XML `.vtp`, binary or ascii) in OpenFOAM v1912's
  layout, for ParaView.
- Function objects can sample the fields other function objects make
  (`vorticity`, `Q`, `CourantNo`, `pressure`, `fieldAverage` means, ...),
  as in OpenFOAM: for example `surfaces` or `probes` of `vorticity`.
- Field-operation function objects `mag`, `magSqr`, `components`, `add`,
  `subtract`, `grad`, `div`, `Lambda2`, `writeCellCentres`,
  `writeCellVolumes` and `turbulenceFields`, and `volFieldValue`, validated
  against OpenFOAM v1912.
- `volFieldValue` on a `cellZone` and `surfaceFieldValue` on a `faceZone`
  (`phi`, following the zone's flipMap) or a `sampledSurface` cuttingPlane,
  validated against OpenFOAM v1912 serial and decomposed.
- Function objects in the compressible solvers: `MachNo`, `wallHeatFlux`,
  and `yPlus` and `wallShearStress` (in Pa), validated against OpenFOAM
  v1912 on a rhoPimpleFoam cavity with heated walls, laminar and kOmegaSST
  (wallHeatFlux adds alphat). `-postProcess`
  of compressible cases now reads T and rho at every time. `CourantNo`,
  `PecletNo` and `pressure` use the mass flux and rho there (they were
  computed as if incompressible), and `-func totalPressureCompressible` is
  accepted.
- `flowType`, `lambVector` and `PecletNo` function objects, validated against
  OpenFOAM v1912.
- `ddt`, `ddt2`, `zeroGradient`, `surfaceInterpolate`, `flux`,
  `patchProbes`, `continuityError`, `timeInfo` and `runTimeControl`
  (stop on residuals, iterations, wall time or time step) function objects,
  validated against OpenFOAM v1912 (timeInfo: the layout).
- `fieldExtents`, `histogram`, `fieldValueDelta`, `limitFields`, `reference`,
  `momentum`, `abort`, `setTimeStep`, `timeActivatedFileUpdate`,
  `fieldCoordinateSystemTransform`, `processorField`, `heatTransferCoeff`,
  `proudmanAcousticPower`, `DESModelRegions` and `removeRegisteredObject`
  function objects, validated against OpenFOAM v1912; runTimeControl and
  abort now stop every solver.
- `fluxSummary`, `surfaceDistance`, `blendingFactor`, `nearWallFields`,
  `streamFunction` and `vtkWrite` function objects, validated against
  OpenFOAM v1912 (fluxSummary tables and vtkWrite files identical).
- `setFlow` (function mode), `valueAverage`, `writeDictionary`, `Curle`,
  `randomise`, `columnAverage` and `energyTransport` (transient, single
  phase) function objects, validated against OpenFOAM v1912 (randomise
  and columnAverage fields identical).
- `ensightWrite` function object: EnSight Gold output (ascii and C binary)
  identical to OpenFOAM v1912's on hexahedral, prismatic and polyhedral
  meshes.
- `regionSizeDistribution` function object: droplet size distributions
  and liquid-core/background fields, identical to OpenFOAM v1912's output.
- `stabilityBlendingFactor` function object (non-orthogonality, skewness,
  face weight and cell-centre gradient criteria), identical to OpenFOAM
  v1912's counts and indicator field. Function objects now also see the
  fields loaded by `readFields`, and fields on empty patches written as
  `calculated` with `patchType empty` (checkMesh `-writeFields`) are read.
- `systemCall` function object (shell commands at execute, write and end,
  not run for root, as in OpenFOAM v1912).
- `thermoCoupleProbes` function object (bead temperatures with convection
  and radiation, restart state in `functionObjectProperties`), identical to
  OpenFOAM v1912 with tight ODE tolerances. `readFields` registers a field
  under its file name, as OpenFOAM does.
- `mapFields` function object (cell-volume and face-area overlap mapping
  onto another region's mesh), identical to OpenFOAM v1912's
  `cellVolumeWeight` and `correctedCellVolumeWeight` mappings to round-off,
  also with `patchMap` and `cuttingPatches`.
- `AMIWeights` function object (cyclicAMI weight-sum and neighbour-count
  statistics): counts identical to OpenFOAM v1912, weight sums to 1e-7.
- `-postProcess -func <call>` / `-funcs <list>`: function objects named on
  the command line (`mag(U)`, `flowRatePatch(name=outlet)`,
  `patchAverage(name=inlet, fields=(p U))`, ...), validated against
  OpenFOAM v1912's `-postProcess -func` on 24 calls.
- Decomposed runs: `surfaces` cuttingPlane cells and `surfaceFieldValue`
  faceZone faces on processor boundaries now match OpenFOAM v1912's
  decomposed run.
- `cuttingPlane` surfaces as OpenFOAM v1912 cuts them (a tetrahedral split
  of the mesh, exact with `regularise false`, and on planes along mesh
  lines with the default), with point values for `interpolate true`; `plane`
  surfaces with `interpolate true` write the cut points with their values.
- `streamLine` in decomposed runs: particles cross processor patches and
  the tracks are written by the master in OpenFOAM v1912's order; cellPoint
  point values on processor patches now add every processor's cells, so
  parallel `sets`, `probes` and stream lines match the serial values.
  Validated against OpenFOAM v1912 on pitzDaily with 3 and 4 processors.
- RAS models `v2f` and `kEpsilonPhitF` with the `v2WallFunction` and
  `fWallFunction` wall conditions, validated against OpenFOAM v1912 on
  pitzDaily (fields agree to about 1e-7).
- Function objects `fieldMinMax`, `probes`, `surfaceFieldValue` (patches),
  `fieldAverage`, `vorticity` and `Q`, writing OpenFOAM's files and
  validated against OpenFOAM v1912 (`docs/function-objects.md`).
- Decomposed runs: `mpirun -np <n> vela -parallel` runs decomposePar cases
  (`docs/parallel.md`). Processor patches are coupled patches with ghost
  cells filled by the halo exchange (OpenFOAM's processorFvPatch weights
  and deltas); matrices carry processor halo columns; GAMG keeps processor
  faces as interface entries on every coarse level (coarsened halo) and
  solves its coarsest level over all processes. Each process uses its
  share of the node's cores for OpenMP unless `OMP_NUM_THREADS` is set.
- `cyclic` patches (translational, rotational, and the default transform
  when the halves are parallel), as ghost cells
  shared by every fv operator, interface entries in the LDU solvers (Krylov,
  smoothers, GAMG agglomeration across the coupling) and meshWave wall
  distance across the coupling. Validated against OpenFOAM v1912 on a
  periodic laminar channel and on a duct with cyclic sides (k-omega SST and
  k-epsilon). Other coupled patch types are refused by name.
- A halo hook (`linalg::HaloExchange`) for distributed matrices, called
  before every row product.
- fvOptions (`constant/fvOptions` or `system/fvOptions`) for the momentum
  and turbulence equations: `scalar/vectorSemiImplicitSource`,
  `scalar/vectorFixedValueConstraint`, `meanVelocityForce`, `limitVelocity`,
  `velocityDampingConstraint`, `explicitPorositySource` (DarcyForchheimer,
  fixedCoeff, powerLaw), `actuationDiskSource` and `rotorDisk`, with
  `all`/`cellZone`/`cellSet`/`points` selections and time limits.
- MRF zones (`constant/MRFProperties`) in simpleFoam and pimpleFoam cases.
- `tests/fvOptions/openfoam_validation.sh`: every option and MRF against
  OpenFOAM v1912, with a must-fail control per case
  (`docs/fv-options.md`).
- `codedFixedValue` boundary conditions (scalar and vector): the `code`,
  `codeInclude` and `localCode` entries are compiled at run time with the
  system C++ compiler against VelaCFD's subset of the OpenFOAM interface,
  cached in `<case>/dynamicCode`, and validated against OpenFOAM v1912 by
  `tests/coded/openfoam_validation.sh` (`docs/coded.md`).
  `VELA_ALLOW_SYSTEM_OPERATIONS=0` refuses them.
- `codedMixed` boundary conditions and the `scalarCodedSource` and
  `vectorCodedSource` fvOptions (`codeAddSup`, `codeSetValue`/
  `codeConstrain`, `codeCorrect`), compiled the same way.
- Generalised-Newtonian (strain-rate dependent) laminar viscosity:
  `transportModel` CrossPowerLaw, BirdCarreau, HerschelBulkley, powerLaw and
  Casson, with the laminar, RAS (except kOmegaSSTLM) and LES models; also
  used by yPlus, wallShearStress and scalarTransport.
- Turbulence models (validated against OpenFOAM v1912): RAS realizableKE and
  SpalartAllmaras; LES Smagorinsky, WALE and kEqn with the cubeRootVol,
  maxDeltaxyz and Prandtl filter widths; DES SpalartAllmarasDES/DDES and
  kOmegaSSTDES/DDES. Wall functions nutUSpaldingWallFunction and
  nutLowReWallFunction.
- More turbulence models, also validated against OpenFOAM v1912: RAS
  kOmegaSSTLM (gamma-ReThetat transition, T3A), LES SpalartAllmarasIDDES and
  kOmegaSSTIDDES with the IDDESDelta filter width (the wall distance now
  also carries the nearest wall's normal).
- LES filter widths vanDriest (recomputed from the flow every
  `calcInterval` steps), smooth and maxDeltaxyzCubeRoot, validated against
  OpenFOAM v1912.
- Device-resident decomposed runs on GPUs: when NCCL is installed (loaded
  at run time from `libnccl.so.2`; `VELA_NCCL=0` turns it off), halo
  exchanges go GPU to GPU as NCCL sends and receives queued on the stream,
  the linear solvers' global sums stay on the device (gathered and added
  in rank order, bit-identical to the MPI path), and GAMG gathers its
  agglomerated coarse levels on the device, so nothing waits for the host
  and solver loops run as CUDA graphs as in serial runs. The log says
  which path is used (`Exchanges:`).
- Adaptive mesh refinement (`dynamicRefineFvMesh`) in laminar `pimpleFoam`
  and `interFoam` cases: hexahedral refinement and unrefinement with
  OpenFOAM v1912's cell selection, 2:1 balancing, buffer layers and field
  mapping, writing `<time>/polyMesh` with the refinement data. Validated
  against OpenFOAM v1912 on a 3-D cavity (1e-13) and damBreakWithObstacle
  (2e-10), compared by cell position with `tests/solvers/compare_refined.py`.
- Adaptive mesh refinement in `pimpleFoam` with turbulence: the RAS models
  `kEpsilon`, `RNGkEpsilon`, `kOmega`, `kOmegaSST` and `SpalartAllmaras`
  and the LES models `Smagorinsky`, `kEqn` and `WALE` (`cubeRootVol`
  delta). Validated against OpenFOAM v1912 on the refined 3-D cavity with
  kEpsilon (1e-12) and kOmegaSST (5e-10).
- sonicFoam cases (`velaSonic`, or `vela` with `application sonicFoam`):
  transient trans-sonic and supersonic gas flow with the transonic
  pressure equation, laminar and turbulent. Validated against OpenFOAM
  v1912 on the shockTube, forwardStep and prism tutorials (new gate
  `tests/compressible/sonic_validation.sh`).
- rhoPorousSimpleFoam cases (`velaRhoPorousSimple`, or `vela` with
  `application rhoPorousSimpleFoam`): porosity zones from
  `constant/porosityProperties`, pressure-explicit and pressure-implicit
  (tensorial rAU, tensor-diffusivity pressure Laplacian). Validated against
  OpenFOAM v1912 on the angledDuct tutorials (new gate
  `tests/compressible/porous_validation.sh`).
- `supersonicFreestream` velocity condition (Prandtl-Meyer turning of a
  supersonic far field).
- rhoCentralFoam local time stepping (`localEuler`, rDeltaT from the
  central-scheme wave speeds with `maxCo`, `maxDeltaT` and
  `rDeltaTSmoothingCoeff`) and JANAF thermodynamics (`thermo janaf`,
  validated with rhoCentralFoam).
- `maxwellSlipU`, `smoluchowskiJumpT` (rarefied-gas walls) and
  `partialSlip` (vectors) boundary conditions.
- Validated against OpenFOAM v1912 with new rhoCentralFoam gates:
  LadenburgJetLTS, forwardStepLTS (JANAF) and forwardStepRarefied.
- `advective` and `waveTransmissive` (non-reflecting outflow, with the
  field's ddt scheme and optional relaxation towards `fieldInf` over
  `lInf`) and `totalTemperature` boundary conditions. Validated against
  OpenFOAM v1912 on the LadenburgJet60psi rhoCentralFoam tutorial (at
  write precision) and the full sineWaveDamping rhoPimpleFoam tutorial,
  both new validation gates.
- fieldAverage means are visible to fvOptions (`URef UMean` of
  `acousticDampingSource`, as in the sineWaveDamping tutorial).
- `twoLiquidMixingFoam` cases: two miscible incompressible liquids, the
  fraction transported by explicit MULES (with sub-cycles) and diffused
  with `Dab + alphatab nut`, momentum and `p_rgh` as interFoam's without
  surface tension; laminar, RAS or LES. Validated against OpenFOAM v1912
  on the lockExchange tutorial (five variants) in
  `tests/multiphase/two_liquid_openfoam_validation.sh`.
- `driftFluxFoam` cases: two incompressible phases as one mixture, the
  dispersed phase settling with a drift-flux relative velocity (`simple` or
  `general`), mixture viscosity from `plastic`, `BinghamPlastic` or
  `slurry`, and laminar, `kEpsilon` or the new `buoyantKEpsilon` model.
  Validated against OpenFOAM v1912 on the dahl tutorial (nine variants,
  ~3e-10) in `tests/multiphase/drift_flux_openfoam_validation.sh`.
- `energySpectrum` function object (kinetic energy spectrum of U on an
  N x N x N box), identical to OpenFOAM v1912 when the box size is a power
  of two; for other sizes v1912's binning depends on round-off (reported as
  approximated).
- `multiphaseEulerFoam` cases (OpenFOAM v1912's N-phase incompressible
  Euler-Euler solver): any number of phases, each with its own velocity,
  explicit MULES with interface compression and limitSum, drag
  (SchillerNaumann, Ergun, Gibilaro, GidaspowErgunWenYu,
  GidaspowSchillerNaumann, SyamlalOBrien, WenYu, interface, blended),
  virtual mass, surface tension with contact angles, MRF zones; laminar
  phases. Validated against OpenFOAM v1912 on the bubbleColumn,
  damBreak4phase and mixerVessel2D tutorials (~1e-8) in
  `tests/multiphase/multiphase_euler_openfoam_validation.sh`.
- `fluxCorrectedVelocity` boundary condition (the outlet velocity's normal
  component set from the flux).
- `twoPhaseEulerFoam` cases: two compressible phases, each with its own
  velocity and temperature, coupled by blended interfacial drag
  (SchillerNaumann, Ergun, WenYu, GidaspowErgunWenYu, segregated; linear
  or no blending), virtual mass (constantCoefficient),
  heat transfer (RanzMarshall), lift (constantCoefficient, Tomiyama), wall
  lubrication (Antal, Frank, Tomiyama) and turbulent dispersion
  (constantCoefficient, LopezDeBertodano, Burns, Gosman); explicit MULES for the fraction with the
  relative flux and compressibility source, the partial-elimination
  pressure corrector, constant, isothermal or IATE bubble diameters,
  laminar or turbulent phases (RAS `kEpsilon` per phase or
  `mixtureKEpsilon` for the pair; LES `Smagorinsky`, `SmagorinskyZhang`,
  `continuousGasKEqn` and `NicenoKEqn`), the `phasePressure` and
  `kineticTheory` particle phases with `implicitPhasePressure`, the `interstitialInletVelocity`
  inlet, MRF zones, and semi-implicit
  fvOptions sources of phase mass, momentum and energy. Validated against
  OpenFOAM v1912 on the laminar, RAS and LES bubbleColumn, the
  bubbleColumnIATE and the laminar and RAS fluidisedBed tutorials
  plus bubble columns with the lift, wall-lubrication and
  turbulent-dispersion models switched on (seventeen variants, ~1e-8, the
  laminar fluidised bed 1.5e-7 after 10 steps; the injection
  sources and an MRF zone in the L2 norm) in
  `tests/multiphase/two_phase_euler_openfoam_validation.sh`.
- Field files: `referenceLevel` is now applied (added to the internal and
  patch values, as OpenFOAM reads it) instead of being kept as an unused
  entry.
- fvOptions in an `options` sub-dictionary of `constant/fvOptions` (as the
  twoPhaseEulerFoam injection tutorial writes them) are now read.
- `prghPressure` boundary condition (`p_rgh` from a given `p` and the
  density at the face).
- The `externalCoupled` function object in `chtMultiRegionSimpleFoam` and
  `chtMultiRegionFoam`: file-based exchange of patch values with an
  external program (lock-file handshake, `initByExternal`,
  `calcFrequency`, the stop actions, `fixedValue` and `mixed` patches,
  patch geometry files). Validated against OpenFOAM v1912 on the
  externalCoupledHeater tutorial and a solids case with a mixed patch,
  including the exchanged files. The tutorial's `energyCoupling` loops
  are refused by name.
- `systemCall`, `thermoCoupleProbes`, `vtkWrite`, `ensightWrite`,
  `AMIWeights`, `mapFields`, `nearWallFields`, `columnAverage`,
  `regionSizeDistribution` and `stabilityBlendingFactor` in decomposed runs,
  as OpenFOAM v1912 (the same files as v1912's decomposed run).
- `interCondensatingEvaporatingFoam` cases: a liquid and its vapour with
  temperature-driven condensation and evaporation (the v1912 `constant`
  phase-change model), a temperature equation with latent heat, laminar or
  RAS/LES on the mixture. Validated against OpenFOAM v1912 on the
  condensatingVessel tutorial and an evaporating pool (fields within ~1e-9,
  kOmegaSST within ~4e-8), with must-fail and determinism gates
  (`tests/multiphase/condensating_evaporating_openfoam_validation.sh`).
- `laplacianFoam` (diffusion of `T` with `DT` from transportProperties or
  a `DT` field; writes `gradTx`, `gradTy`, `gradTz` and `flux`) and
  `financialFoam` (Black-Scholes, with its raw `V` and `delta` graphs),
  validated against OpenFOAM v1912 on the flange and europeanCall tutorials
  (fields agree to about 2e-10).
- The `inverseDistance` motion diffusivity works through cyclic patches and
  in decomposed runs, and `inverseVolume` in decomposed runs (validated on
  the deforming channel on 4 processes).
- Laplacian mesh motion in decomposed runs where a cyclic patch meets the
  processor faces or is split between processors (processorCyclic).
- `velocityLaplacian`, `displacementComponentLaplacian` and
  `solidBodyDisplacementLaplacian` mesh-motion solvers
  (`dynamicMotionSolverFvMesh`), validated against OpenFOAM v1912 on the
  moving cone (5e-9) and the turning deforming channel (1e-12).
- `dynamicMultiMotionSolverFvMesh`: one motion solver per cellZone
  (validated against OpenFOAM v1912 on the two-zone deforming channel,
  1e-12).
- `overPimpleDyMFoam` cases: transient incompressible PIMPLE on overset
  meshes in motion, with the inverseDistance or cellVolumeWeight stencil
  recomputed after each motion and the interpolated cells coupled into the
  linear solvers through OpenFOAM's extended face addressing; `kEpsilon`,
  `oversetAdjustPhi` and Laplacian mesh motion. Validated against OpenFOAM
  v1912 on the simpleRotor (fields to about 1e-11), cylinder (3e-11) and
  twoSimpleRotors (bit-identical stencils, fields to about 1e-10) tutorials,
  with identical cell types and time steps.
- `overSimpleFoam` cases: steady incompressible SIMPLE on overset meshes
  (laminar or `kEpsilon`), validated against OpenFOAM v1912 on the aeroFoil
  tutorial (identical cell types, fields to about 1e-9).
- Rotational `cyclicPeriodicAMI` (a rotational `periodicPatch`) with
  OpenFOAM v1912's image search and stored `nTransforms` (also `nSectors`,
  `maxIter`), and `cyclicSlip` patches (read as `cyclic`). Validated against
  OpenFOAM v1912 with pimpleFoam on a rotor/stator annular sector whose rotor
  is offset by 7 degrees (static, and turning 52 degrees so the images and
  nTransforms change; fields agree to about 1e-11) and on the
  annularCombustorTurbine mesh with its turbine zone turning.
- Polynomial thermophysical properties for fluids: `icoPolynomial`
  density, `hPolynomial` heat capacity and `polynomial` transport (`<8>`
  coefficients), as in the heatExchanger tutorial. Validated against
  OpenFOAM v1912 in chtMultiRegionFoam and on the heatExchanger tutorial
  (without its porosity source, which is still refused).
- Finite-rate chemistry in `reactingFoam` cases: the laminar combustion
  model with (ir)reversible Arrhenius, third-body and Lindemann / Troe
  fall-off reactions (equilibrium constants from the janaf Gibbs energy),
  and the `EulerImplicit` and `ode` (seulex, Rosenbrock34) chemistry
  solvers, one GPU thread per cell; the reaction rates feed the species
  equations and `Qdot` the energy equation. Validated against OpenFOAM
  v1912 on counterFlowFlame2D to 0.1 s (flame forming, ~1e-9) and on the
  GRI-Mech 3.0 counterFlowFlame2D_GRI (53 species, ~1e-11).
- Turbulent combustion models `PaSR` and `EDC` (versions v1981 to v2016)
  for reactingFoam and rhoReactingFoam, validated against OpenFOAM v1912
  on counterFlowFlame2D with kEpsilon (~1e-9, kappa included).
- `rhoReactingFoam` cases: reactingFoam with `heRhoThermo` and
  rhoPimpleFoam's pressure corrector, validated against OpenFOAM v1912 on
  counterFlowFlame2D with chemistry to 0.1 s (~5e-9).
- `reactingTwoPhaseEulerFoam` cases (`basicTwoPhaseSystem`, pure laminar
  phases): the Euler-Euler two-phase solver runs OpenFOAM v1912
  reactingEulerFoam's algorithm (blending by the continuous fractions, drag
  and virtual mass in the momentum matrices before relaxation, the drag
  recomputed for the pressure correctors, the energy equation's kinetic
  energy and pressure work), with SchillerNaumann and segregated drag,
  constantCoefficient virtual mass and RanzMarshall heat transfer, linear
  or no blending, constant or isothermal diameters. Validated against
  OpenFOAM v1912 on the laminar bubbleColumn tutorial (~1e-8 over 0.1 s) in
  `tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh`.
- `vela setFields`: OpenFOAM's setFields without OpenFOAM installed. Reads
  system/setFieldsDict (defaultFieldValues and regions) and supports the
  cell sources boxToCell, rotatedBoxToCell, sphereToCell, cylinderToCell,
  labelToCell, cellToCell, zoneToCell, nearestToCell, fieldToCell,
  nbrToCell and faceToCell, and the face sources boxToFace, patchToFace,
  labelToFace, faceToFace, zoneToFace, normalToFace and cellToFace.
  Internal and boundary values match OpenFOAM v1912 on 20 tutorials and
  on every source and boundary-condition rule tested
  (tests/utilities/openfoam_validation.sh).
- solarLoad radiation in the buoyant solvers: direct, sky-diffuse and
  ground-reflected sunlight per band on the walls (`qr`,
  `qprimaryRad_<band>`), fixed or calendar-tracked sun, constant,
  fair-weather and theoretical-maximum loads, and v1912's shading rays.
  Validated against OpenFOAM v1912 on the simpleCarSolarPanel tutorial
  (without reflected rays) and four shading cases in
  `tests/heatTransfer/solar_validation.sh`; reflected rays are refused.
- `adjointShapeOptimizationFoam` with the `adjointOutletPressure` and
  `adjointOutletVelocity` conditions, validated against v1912 on the
  pitzDaily tutorial.
- `SRFSimpleFoam` and `SRFPimpleFoam` (single rotating frame, `Urel`,
  `constant/SRFProperties` with the `rpm` model) with the `SRFVelocity` and
  `SRFFreestreamVelocity` conditions, validated against v1912 on the mixer
  and rotor2D tutorials.
- The 3D thermal baffle (`compressible::thermalBaffle`, the thermalBaffle
  region model) in `buoyantSimpleFoam`, `buoyantPimpleFoam`,
  `rhoSimpleFoam` and `rhoPimpleFoam`: the solid region is extruded from
  the baffle faces (written to `constant/<region>/polyMesh` in OpenFOAM's
  order), solved with a heat source `Q` before the fluid's energy
  equation and coupled to both sides. Validated against OpenFOAM v1912 on
  the whole circuitBoardCooling tutorial. `mappedWall` patches now count
  as walls for wall functions and wall distance.
- `wallBoundedStreamLine` function object (tracks over wall faces along a
  near-wall velocity, `patchSeed` seeds), tracks identical to OpenFOAM
  v1912 on a graded 3D cavity.
- `XiFoam` cases: premixed turbulent combustion with the Weller b-Xi
  flame wrinkling model (`heheuPsiThermo` with `homogeneousMixture` or
  `inhomogeneousMixture`, absolute enthalpy and the unburnt-gas enthalpy,
  constant or Gulders laminar flame speed, unstrained / equilibrium /
  transport Su and fixed / algebraic / transport Xi models, ignition
  sites), the `multivariateSelection` convection scheme and the bounded
  `01` forms of the limited schemes. Validated against OpenFOAM v1912 on
  moriyoshiHomogeneous (~1e-12 over 200 steps with upwind enthalpy
  convection).
- `XiDyMFoam`: premixed b-Xi combustion on moving meshes (motion solvers and solid-body motion), matching OpenFOAM v1912's mesh update, `correctPhi`, `rhoUf` and `dpdt` handling; ignition cells follow the moving mesh.
- XiFoam and XiDyMFoam accept the LES model `kEqn` (epsilon from `Ce k^1.5/delta`, as v1912); the XiDyMFoam tutorial annularCombustorTurbine runs and matches v1912.
- `cylindricalInletVelocity` (axial, radial and swirl velocity as Function1s of time).

### Changed

- Decomposed GPU runs gather linear systems of at most 100000 cells over
  all processes (`VELA_GATHER_SOLVE_CELLS`; CPU runs only when it is set)
  and solve them on every process as in a serial run, instead of
  exchanging halos and reducing over the processes at every iteration, so
  small cases no longer slow down on several GPUs.
- Automatic launch graphs (`VELA_AUTO_GRAPH`) also run in decomposed GPU runs
  that exchange through NCCL; queued launches are flushed before every
  exchange.
- `PBiCGStab` runs as a device loop, like `PCG`: every scalar of the
  iteration stays on the device, so a solve no longer waits for the host
  at each of its five reductions per iteration (`VELA_PBICGSTAB_DEVICE=0`
  restores the host loop). Same results. Used by the U, h/e, k and epsilon
  equations of most compressible and buoyant tutorials.
- multiphaseInterFoam: the alpha equation no longer waits for the device
  (phase-fraction statistics are reduced on the device and printed once
  per time step, the phic limit stays on the device) and no longer
  uploads the drift-correction face mask every sub-cycle. Same results
  and log.
- Single-precision builds detect a singular coarsest GAMG level (pure
  Neumann pressure) at a pivot ratio of 1e-5 instead of 1e-10, so float
  rounding no longer hides the singularity and blows up the constant
  null-space component of the coarse correction.
- An explicit `preconditioner GAMG` now applies `nVcycles` V-cycles
  (default 2, as in OpenFOAM) instead of one, and reads its GAMG settings
  from the `preconditioner` sub-dictionary as OpenFOAM does.
- The single-kernel PCG for small systems copies all its per-cell data
  (residual, diagonals, colour order and row layout) into shared memory
  where the GPU allows it (opt-in shared memory, e.g. up to ~2900 cells on
  an A100), so each step of its loop waits on global memory only for the
  coefficients. Same results bit for bit; `VELA_PCG_FUSE_SHARED=0` keeps
  the previous kernel. interFoam, rhoCentralFoam and the multi-region
  solver reuse the same device blocks every time step, as the other
  solvers do, so more of their launch sequences replay as CUDA graphs.
- GAMG on vector equations (e.g. `U` in `rhoSimpleFoam` squareBend) sums
  the coarse off-diagonal coefficients once for all components and then
  only updates the coarse diagonals, computes all initial residuals in two
  reductions, and queues the components' solves without waiting for the
  device in between. The coarsest-level inverse (up to 40 cells) runs in
  shared memory. Same results bit for bit.
- PCG on small systems (up to 2560 cells, e.g. tutorial-size `interFoam`
  and `pimpleFoam` cases) runs its whole solve as one GPU kernel, with the
  direction and preconditioned residual in shared memory. Same results
  bit for bit; interFoam damBreak goes from 8.2 to 6.0 ms per time step on
  an A100 (level with brae). `VELA_PCG_FUSE_CELLS=0` turns it off.

- Fewer host waits per time step in transient solvers: the Courant
  number, continuity errors and the interFoam phase-fraction log each take
  one reduction instead of two to six, the Courant number is no longer
  computed twice per step for `adjustTimeStep`, and every linear solver
  computes its normalisation factor and initial residual in one reduction.
  About 24 fewer host waits per interFoam step. Results are bit-identical.
- smoothSolver works on colour-ordered copies of its vectors from 65,536
  cells on (`VELA_GS_PERMUTE_CELLS`, 0 disables), so each colour of a
  Gauss-Seidel sweep reads and writes consecutive memory; its residual sums
  still run in cell order. Its residual pass keeps the row sums in
  registers, and a matrix builds its row-ordered and colour-ordered
  coefficient copies in one pass. Results are bit-identical.
- GAMG smooths its coarse levels block-locally: one GPU kernel per sweep
  instead of one per colour (about 6). With face-area agglomeration and the
  level sweeps, the 1M-cell pitzDaily case needs 392 pressure V-cycles over
  30 iterations instead of 710 (OpenFOAM: 393). `VELA_GAMG_BLOCK_GS=0`
  restores multicolour sweeps.
- Faces of `empty` patches (about half of all faces in a 2D case) are no
  longer evaluated: empty patch conditions set no values or coefficients,
  and face loops stop before a trailing empty patch (the usual blockMesh
  layout). Patch function objects (forces, ...) skip empty patches, as
  OpenFOAM, where they have no faces. Results are unchanged; on the CPU
  backend `VELA_POISON_ALLOC=1` fills new memory with NaN to check that no
  unset value is read.
- The momentum equation computes grad(U) once for its convection, stress
  and non-orthogonal laplacian terms (three times before), and each
  turbulence transport equation shares grad(k), grad(epsilon), ... between
  convection and laplacian. Results are bit-identical.
- Multicolour Gauss-Seidel sweeps (smoothSolver and the finer GAMG
  levels) read their coefficients from a colour-ordered sliced ELLPACK copy,
  so neighbouring threads read neighbouring memory. Same entries in the
  same order: results are bit-identical.
- Equation matrices fill, add and negate their boundary coefficients only
  up to the trailing empty-patch faces (half of all faces in a 2D case),
  and the explicit stress term no longer pre-fills its tensor field.
  Results are bit-identical.
- Fewer small kernels and host waits per iteration in turbulence models:
  uniform patch parameters (fixedValue, calculated, zeroGradient,
  fixedGradient, inletOutlet) stay implicit instead of being filled per
  patch; `bound()` checks cells and boundary faces in one reduction;
  implicit Sp/SuSp source terms are added in place
  (`FvMatrix::addSp`/`addSuSp`) instead of through a whole matrix. Results
  are bit-identical.
- Equation matrices are created, added, subtracted and negated with one
  kernel each instead of one per coefficient array (up to eight), and the
  remaining turbulence models (LaunderSharmaKE, kEpsilonPhitF, v2f) add
  their Sp/SuSp terms in place. Bit-identical.
- Setting the pressure reference cell is one kernel instead of two values
  copied to the host and back (two host waits per pressure solve in
  closed domains). Bit-identical.
- Gauss-Seidel sweeps read each component's still-iterating flag once per
  row instead of once per coefficient, and are specialised for one, two
  and three components. Bit-identical.
- Automatic CUDA graphs on meshes of up to 300000 cells: kernel launches
  are queued and flushed in order before anything that needs the device,
  and a launch sequence that repeats exactly (same kernels, sizes, pointers
  and values) is recorded as a CUDA graph once and replayed after that. On
  pitzDaily every launch outside the solver loops repeats from the second
  iteration on. Bit-identical by construction. `VELA_AUTO_GRAPH=0` turns it
  off (see `docs/architecture.md`).
- smoothSolver computes the normalisation factors and initial residuals of
  all components with two reductions (host waits) instead of three per
  component. Same values.
- Boundary evaluation and the value/gradient coefficients launch one kernel
  for each run of up to 8 plain mixed-type patches (fixedValue,
  zeroGradient, calculated, inletOutlet, ...) instead of one per patch.
  Bit-identical.
- GPU reductions combine their per-block partial sums in parallel (one
  thread did it, ~200 us per million-cell sum): 11% faster per iteration
  at 1M cells.
- Moving meshes: GAMG solvers of the same mesh share one agglomeration (p
  and pcorr), as OpenFOAM keeps one per mesh, and a mesh move that keeps the
  coupled faces reuses the face addressing instead of uploading it again.
  The moved mesh's face geometry and swept volumes are computed on all CPU
  cores (GPU builds too). mixerVesselAMI2D at 110k cells: 0.48 -> 0.36 s
  per step on the CPU. Bit-identical.
- `compressibleInterFoam` builds its pressure face mask once instead of in
  every corrector. Bit-identical.
- Changelog entries are now fragments in `changelog.d/` (one file per PR),
  folded into `CHANGELOG.md` at release time by `ci/changelog/collect.py`, so
  parallel PRs no longer conflict on the changelog.
- Wildcard (`".*"`) boundary entries give empty patches the empty
  condition, as OpenFOAM does; trailing tokens after a mesh-motion
  `diffusivity` are reported as ignored instead of refused. Overset meshes
  move by displacement, as dynamicOversetFvMesh does.
- README: an up-to-date "What it runs" overview of the supported OpenFOAM
  applications, models and features, linking to their docs.

### Fixed

- `pressureInletOutletVelocity` now re-reads the flux sign at every
  boundary update, as OpenFOAM (whose update evaluates the patch and so
  clears its updated flag). Before, the inflow mask set when the momentum
  equation was assembled was kept until the next assembly, so a face whose
  flux turned to inflow in one pressure corrector kept zero gradient in the
  next (and `totalPressure` saw that velocity).
- Contact-angle walls (`alphaContactAngle`, `timeVaryingAlphaContactAngle`,
  `dynamicAlphaContactAngle`) with the `gradient` or `zeroGradient` limit
  read unset wall values in their first evaluation; they now start from
  OpenFOAM's constructed value (the cell value plus the stored gradient).
  Volume fields' boundary values start at zero. The interFoam
  capillaryRiseDynamic gate runs with 4 OpenMP threads, since its
  noise-decided contact angle makes the result depend on the order of the
  parallel sums.
- Laplacian mesh motion now evaluates fixed-value and slip point
  conditions in patch order, as OpenFOAM does: where a slip wall meets a
  later fixed-value patch (a sliding lid's corner points), the fixed value
  wins instead of being projected onto the wall.
- pimpleFoam on a moving mesh without a fixed pressure level: the flux
  balance (adjustPhi) uses the flux relative to the mesh, as OpenFOAM
  does; a moving wall no longer stops the run.
- `displacementLaplacian` on planar 2-D meshes whose empty patch holds both
  the front and the back plane: the points are held in the plane of their
  own faces (the patch's mean normal was zero and the points became NaN).
- `volFieldValue` without `regionType` now uses all cells, as OpenFOAM.
- `-postProcess` takes each time's index from `<time>/uniform/time` (else its
  position in the list of times), as OpenFOAM; it counted the processed times.
- Restarts with `adjustTimeStep` continue from the time step written in
  `<time>/uniform/time`, as OpenFOAM does, instead of controlDict's
  `deltaT`.
- Compressible solvers (`rhoSimpleFoam`, `rhoPimpleFoam`): the momentum
  corrector now assigns `HbyA - rAU grad(p)` to U's assignable boundary
  values before re-evaluating them, as OpenFOAM does, so a mapped patch
  sampling a later patch sees the same values (validated on a mapped
  laminar channel).
- Mapped patches in decomposed cases: `offsets` written by decomposePar as
  `nonuniform List<vector>` (or `nonuniform 0()`) are now read.
- The incompressible momentum corrector now assigns `HbyA - rAU grad(p)` to
  the boundary values of U's assignable patches before re-evaluating them,
  as OpenFOAM's `U = HbyA - rAU*fvc::grad(p)` (with the blending of
  `inletOutlet` and `pressureInletOutletVelocity`). A patch whose condition
  reads another patch evaluated after it saw that patch's previous values.
- `cyclicAMI` weights on curved or tilted interfaces: the face overlaps are
  now taken along the two faces' mean normal and measured on the face, as
  OpenFOAM's faceAreaWeightAMI does (they were projected onto the source
  face, which differs where the faces are not parallel). Planar interfaces
  are unchanged.

- `leastSquares` gradients use OpenFOAM v1912's face weights (|Sf|, the
  interpolation weight and the patch-normal boundary delta); they used
  plain 1/|d|^2 weights and differed from OpenFOAM on non-uniform meshes.
- Turbulence models overwrote `fixedValue` patches of `nut` with the model
  value; they now keep their own values, as OpenFOAM (only `calculated`
  and wall-function patches take the model value).
- `pressureInletOutletVelocity` face values are updated with the new
  inflow fraction before the momentum equation is assembled, as OpenFOAM
  evaluates the patch in its `updateCoeffs()`.
- The pressure-equation flux correction is zero on `cyclicAMI` faces, as
  OpenFOAM's `ddtCouplingCoeff`.
- Decomposed runs with a `fixedFluxPressure` patch that only some
  processors hold (compressible, buoyant and incompressible pressure
  equations): the processors exchanged halos a different number of times
  and the run stopped with an MPI error. The pressure's boundary conditions
  are now corrected once, on every processor.
- fvOptions selected by `points` in decomposed runs could select a cell on
  two processors (the point test used the face numbering of the FvMesh,
  which differs from the polyMesh's next to processor patches).

- `buoyantSimpleFoam`/`buoyantPimpleFoam` overwrote fixed-value `p_rgh`
  patches when forcing `p_rgh = p - rho g.h` at start-up; OpenFOAM keeps
  them. Open-outlet cases with gravity and a compressible gas were off by
  up to 4% after the first momentum predictor.
- `inletOutlet` and `outletInlet`, between their first update with a flux
  and their first evaluation, take their normal gradient from their
  coefficients, as OpenFOAM, rather than from the file's `value` (an outlet
  whose stored value differs from the cell next to it skewed the first
  step's velocity gradient).
- A relaxation factor given by a regular-expression key (such as
  `"(k|epsilon|R)" 0.7;`) stopped the run with "keyword not found" unless
  a `".*"` key also matched; it is now applied.
- `fixedGradient` patches (`fixedFluxPressure` included) report their
  gradient as their snGrad, as OpenFOAM does, also after a field
  relaxation blended their values.
- The p_rgh corrector relaxes the boundary values of `p_rgh` with its cells
  and corrects U with the flux of the relaxed pressure, as OpenFOAM does
  (it matters when `p_rgh` has a relaxation factor).
- GAMG `faceAreaPair` agglomeration weighs faces as OpenFOAM does
  (|Sf/sqrt(|Sf|) * (1, 1.01, 1.02)|, which breaks ties between faces of
  equal area by direction). With plain face areas the aggregates on
  uniform block meshes differed from OpenFOAM's: the v1912 squareBend
  tutorial with its own fvSolution (GAMG, relTol 0.1) drove epsilon
  negative at iteration 3 and stopped at iteration 4. It now converges
  (153 iterations, no bounding). The plain areas stay available as
  `faceAreaWeights magnitude` (fewer V-cycles on some meshes).
- `plane` surfaces cut the cells OpenFOAM v1912 cuts when the plane runs
  along cell faces or through mesh points (one polygon per face, from the
  lower-numbered cell), not the cells on one side only.
- The pressure flux correction (`ddtCorr`) under `CrankNicolson` time
  stepping now matches OpenFOAM: its off-centred history of U and phi is
  advanced on every pressure corrector, as OpenFOAM does. The cavity gate is
  back to the 1e-6 tolerance (fields agree to ~1e-12) and the approximation
  notice is gone.
- `flowRateInletVelocity` with `massFlowRate` in compressible cases no
  longer replaces the stored `value` at start-up (OpenFOAM keeps it until
  the first update).
- The energy boundary conditions derived from a mixed or fixedGradient
  temperature (`mixedEnergy`, `gradientEnergy`) no longer add
  `deltaCoeffs*(he(Tw) - he(T_cell))` to the gradient: OpenFOAM v1912
  evaluates that term with the wall temperature on both sides, so it is
  zero for a pure mixture. Affects `rhoSimpleFoam`/`rhoPimpleFoam` with a
  fixedGradient temperature or a mixed one with a partial value fraction.
- `turbulentMixingLengthDissipationRateInlet` and
  `turbulentMixingLengthFrequencyInlet` take Cmu from the turbulence
  model's coefficients, as OpenFOAM v1912 does (0.0845 for RNGkEpsilon,
  0.22 for v2f and kEpsilonPhitF), instead of the condition's own entry.
- kOmegaSSTLM uses the cell viscosity, not a constant one.
- `meanVelocityForce` re-evaluates the velocity boundary values after its
  correction, as OpenFOAM does; this matters when the selection touches a
  boundary.
- GAMG: the coarsest-level inverse no longer writes past its workspace when
  the matrix holds NaN (it now reports a zero pivot).
- Wall distance across `cyclicAMI` patches paired faces by index, which
  reads the wrong faces (or past the patch) when the two halves differ;
  each face now takes the nearest wall point of the faces it overlaps,
  moved as a periodic image (a deliberate difference from OpenFOAM v1912,
  see docs/solvers.md).
- The `sine` and `square` Function1 read `frequency` as a Function1 of
  time, as OpenFOAM v1912 does (`frequency constant 3000;` was rejected).
- Binary field files from decomposePar with a patch that has no faces on a
  processor (`value nonuniform 0;`, the bare size of an empty list) are
  read instead of failing with "unexpected end of entry".
- `mixed` velocity conditions are no longer assignable in the pressure
  equation (OpenFOAM keeps their own value for `HbyA`); a `mixed` outlet
  velocity now matches OpenFOAM to round-off instead of about 1%. This also
  makes `freestreamVelocity` match OpenFOAM (airFoil2D, added to the solver
  validation), so it is no longer reported as approximated.
- Field relaxation of the pressure blends its boundary values with the
  previous iteration (as OpenFOAM does) instead of re-evaluating them, so
  `freestreamPressure` (whose blend moves with the velocity) now matches
  OpenFOAM and is no longer reported as approximated.
- `bound()` no longer changes the values of fixedValue patches (OpenFOAM
  ignores the assignment there), and a field file without an entry for an
  empty patch gets an empty patch field, as in OpenFOAM.
- `inletOutlet`, `outletInlet` and `freestream` conditions start from the
  file's `value` (as OpenFOAM does) instead of the inlet value, so restarts
  with backflow at an outlet begin from the written state.
- Limited convection schemes (`limitedLinear`, `vanLeer`, `limitedLinearV`,
  ...) now match OpenFOAM to round-off from uniform initial fields; they
  differed by about 1e-5 in the first step. Where a field is flat the
  limiter takes its branch from the sign of a round-off-sized gradient, and
  that round-off came from the mesh geometry: face centres, face areas and
  cell volumes are now computed with OpenFOAM's operations in its order, and
  ASCII numbers are read as OpenFOAM reads them (in long double, then
  rounded to double, which differs from the correctly rounded value for
  about one number in 15000). The geometry now agrees with OpenFOAM's
  `writeCellCentres`/`writeCellVolumes` output bit for bit. The solver
  validation adds the RAS cavity and pitzDaily from their uniform starts.
- The pressure flux of the transonic pressure equation (rhoSimpleFoam,
  rhoPimpleFoam and sonicFoam cases) no longer includes the explicit
  correction of a corrected convection scheme (`linearUpwind`, `LUST`) on
  `div(phid,p)`: OpenFOAM adds that correction as a source only.
- Boundary conditions that name a flux (`phi` keyword: `inletOutlet`,
  `waveTransmissive`, ...) read that flux inside a convection term that
  convects with another one (sonicFoam's `div(phid,p)`), as OpenFOAM does.
- rhoCentralFoam: after the density update the wedge and symmetry patches
  of rho take the new cell values (OpenFOAM's solve corrects them), so
  axisymmetric (wedge) cases match; and the energy patches are updated
  before the viscous energy matrix is assembled, as OpenFOAM, which matters
  for temperature conditions that depend on psi (`totalTemperature`).
- `acousticDampingSource` reads its fields as OpenFOAM v1912 (`UNames`, or
  `U` with default U) instead of `fields`.
- `pRefPoint` on a face or corner between cells (lockExchange's) picks
  the lowest-numbered of the nearest cells, as OpenFOAM's search does,
  instead of the one that rounding put nearest.
- Function objects and solvers that set a field's cell values no longer
  drop its ghost-cell slots (`VolField::setInternal`): with cyclic or
  processor patches the next ghost update wrote past the end of the array.
- Decomposed runs write the values of the cells across on processor patches
  (OpenFOAM's `patchNeighbourField`), not the interpolated face values.
- `columnAverage`: `kqRWallFunction` patches follow the averaged cell
  values, as OpenFOAM.
- Empty ascii field lists (a patch with no faces on a processor) are written
  `nonuniform 0()`, as OpenFOAM writes them at run time.
- `vtkWrite` patch point values (`interpolate yes`) used face centres in the
  solver's face numbering, which differs from the mesh's on processor
  meshes.
- `inletOutlet` and `outletInlet` conditions whose flux has just changed
  direction now give the gradient from their new coefficients (as
  OpenFOAM's mixed `snGrad`) until they are evaluated again; before, the
  stale stored value was used, e.g. in the velocity gradient of the stress
  term on the step where backflow starts.
- Fields are named after their file, as OpenFOAM does, whatever the header's
  `object` says (the condensatingVessel tutorial's `0/U` has `object U.air;`,
  which made the momentum scheme lookup ask for `div(rhoPhi,U.air)`).
- `constantHeatTransfer`: cells that only touch a cell of the other region
  (a shared face) no longer get the full mapped temperature from a
  round-off overlap volume.
- Cell centres and volumes keep the sign of a face pyramid that a moving
  mesh has turned inside out, as OpenFOAM v1912 does (Vela clamped it to
  zero, moving that cell's centre).
- AMI overlaps below 1e-6 of a face are judged against the owner patch's
  face on both sides of the pair, as v1912 does (the neighbour side used its
  own face, so a sliver overlap could be kept on one side only).
- `adjustPhi` (pressure without a fixed level) now treats the outflow
  through `inletOutlet` velocity patches as adjustable, as OpenFOAM does.
- Compressible solvers: after the continuity equation the density takes
  the cell value on symmetry and other constraint patches, and the kinetic
  energy K does too (OpenFOAM evaluates them); this changed results next to
  symmetry planes with more than one outer iteration or limited `div(phi,K)`.
- `symmetryPlane`/`symmetry` gradients of fields whose boundary values were
  not set by the condition (component fields) use the internal values, as
  OpenFOAM.
- `pressureInletOutletVelocity` starts from the file's `value`, as v1912, instead of evaluating the condition at start-up; this changed the first steps of compressible runs whose outlet flux is read by another condition (e.g. `waveTransmissive`).
- Compressible solvers: no `ddtCorr` flux correction on `cyclicAMI` faces, as v1912.
- A `$dict` expansion inside a dictionary that is itself inside a list (e.g. `ignitionSites ({ location (...); $noIgnitionProperties; });`) is read.

### Performance

- CPU backend: the GAMG smoothers `DICGaussSeidel` and `DIC` now apply
  OpenFOAM's DIC sweeps (natural cell order within blocks of 1024 cells)
  instead of running as plain Gauss-Seidel. pimpleFoam pitzDaily at 110k cells
  needs 771 p V-cycles over 18 time steps instead of 4727 (OpenFOAM: 629) and
  runs 2.2x faster. GPUs keep Gauss-Seidel (`VELA_GAMG_DIC=1` opts in; it was
  3x slower on an A100); `VELA_GAMG_DIC=0` turns it off on the CPU.

## [0.2.0] - 2026-12-03

### Added

- Groundwork for decomposed (multi-GPU) runs (`docs/parallel.md`): optional
  MPI build (`VELA_ENABLE_MPI`), `-parallel` reads `processor*/` meshes and
  fields and writes results back per processor, one GPU per process,
  deterministic global reductions (rank-ordered), and the processor-patch
  halo exchange; PCG, PBiCGStab, smoothSolver and GAMG reduce over all processes
  (on identical blocks the distributed solve is bit-identical to the serial
  one).

- `vela` command: runs the solver named by `application` in `controlDict`
  (simpleFoam, pimpleFoam, pisoFoam, icoFoam), with `-help` listing the
  supported applications, models, boundary conditions, schemes and linear
  solvers.
- Notices: settings that are ignored, approximated, defaulted or never read
  (often misspelt keywords, with a "did you mean" hint) are reported after
  setup and after the first iteration; `-notices all` lists everything and
  `-strict` stops on ignored or unread settings.
- Named refusals (`unsupported [...]`, exit code 2) for active
  OpenFOAM.org fvModels or fvConstraints, dynamic meshes, decomposed-only cases,
  `-parallel` and unsupported applications.
- Validation gates: every tight OpenFOAM comparison has a must-fail control
  (nu changed by 0.1% must fail the comparison), and a determinism gate
  (bit-identical repeated runs, with a 1-ULP control) runs as a ctest and
  in the OpenFOAM validation job.
- Function objects from the controlDict `functions` dictionary: `forces`,
  `forceCoeffs`, `scalarTransport`, `solverInfo`, `residuals`, `yPlus` and
  `wallShearStress`, writing OpenFOAM's `postProcessing/` tables and fields
  and validated against OpenFOAM v1912 (`docs/function-objects.md`).
- Boundary conditions: `totalPressure`, `pressureInletOutletVelocity`,
  `flowRateInletVelocity` (volumetric or mass flow rate, optional
  `extrapolateProfile`), `surfaceNormalFixedValue`, `uniformFixedValue`,
  `fixedMean`, `wedge`, `freestream`, `freestreamVelocity`,
  `freestreamPressure`, `turbulentIntensityKineticEnergyInlet`,
  `turbulentMixingLengthDissipationRateInlet` and
  `turbulentMixingLengthFrequencyInlet`. Each is validated against OpenFOAM
  v1912 except `freestreamVelocity` and `freestreamPressure`, which are
  reported as approximated.
- Function1 entries (`constant`, `uniform`, `zero`, `one`, `table`,
  `polynomial`, `sine`, `square` and the ramps) for time-varying boundary
  values.
- Schemes: `vanAlbada` (and its V and 01 forms) and a direction-limited
  `linearUpwindV`.
- `CrankNicolson <psi>` time stepping. The ddt term matches OpenFOAM to
  round-off; the ddtCorr flux correction in the pressure equation is
  approximated and reported as such (p within about 5e-4 of OpenFOAM on the
  developing cavity flow).
- `mixedPrecision yes;` for GAMG (solver or preconditioner): V-cycles run
  in single precision inside the double-precision iteration, which halves
  their memory traffic on large meshes. Off by default.

### Changed

- Linear solvers copy the off-diagonal coefficients into row order once per
  solve, so Gauss-Seidel sweeps, DIC/DILU and matrix products read them
  contiguously instead of gathering them from the face arrays. Results are
  unchanged.
- Faster setup: matrix row addressing and GAMG coarse faces are built with
  linear passes instead of sorts, which roughly halves GAMG agglomeration
  (0.4-0.66 s to 0.24 s for 1M cells on 4 CPU threads). Results are
  unchanged.
- Cell loops (gradients, divergence sums, matrix boundary terms, limiters,
  Courant number) no longer visit faces of `empty` patches, which in 2D
  cases are about half of all cell faces. Results are unchanged.

- GAMG agglomerates by face area (`agglomerator faceAreaPair`, OpenFOAM's
  default) instead of matrix-coefficient magnitude, which needs 15-30% fewer
  pressure V-cycles on pitzDaily (29% at 1M cells). `agglomerator
  algebraicPair` keeps the coefficient weights.
- GAMG reads `postSweepsLevelMultiplier`, `maxPostSweeps`,
  `preSweepsLevelMultiplier` and `maxPreSweeps` (more smoothing sweeps the
  coarser the level, OpenFOAM's defaults 1 and 4).
- Temporary fields of `fvc` operators (gradients, divergences, Laplacians)
  are no longer filled and evaluated before the operator overwrites them,
  and zero-gradient patch parameters are only stored when used: about 200
  fewer GPU kernels per SIMPLE iteration on a small case. Results are
  unchanged.

- The GAMG, PCG and Gauss-Seidel `smoothSolver` iterations run entirely on
  the GPU: with CUDA 12.4 or newer each solve is one CUDA graph with a
  device-side loop (one launch and one status read per solve instead of a
  host round trip per iteration). Results are unchanged.

- GAMG runs all levels below 1024 cells as one GPU kernel per V-cycle and
  inverts the coarsest level on the GPU (no host round trip), and its
  hierarchy now goes down to about 32 cells. `VELA_GAMG_FUSE_CELLS` sets the
  cell limit (0 restores separate kernels per level).
- `smoothSolver` with a Gauss-Seidel smoother solves the components of a
  vector equation (such as momentum) in the same kernels, with unchanged
  results.
- Gradients on `symmetryPlane`, `symmetry` and `wedge` patches now use the
  transformed neighbour value, matching OpenFOAM on tilted symmetry planes
  (previous differences were about 3e-3).
- `mixed`-type conditions (such as `inletOutlet`) now count as fixing the
  level of pressure, so cases with only such outlets need no `pRef`.

- The roadmap now plans 0.2 to 0.6 toward the full feature set of other GPU
  ports of OpenFOAM: compressible (0.4), VOF (0.5) and density-based (0.6)
  solvers, with multi-GPU in 0.3.

- The `Release` workflow can be run manually from `main` with a tag name;
  it then creates the tag itself before publishing.

### Fixed

- CPU backend: scalar sums (`parallel_sum`) used OpenMP's reduction clause,
  which combines the threads' partial sums in whatever order they finish, so
  repeated runs could differ in the last bits; partial sums are now combined
  in thread order.

- CUDA runs on NVIDIA's standard driver: the first solve no longer fails
  with "operation not permitted when stream is capturing" (or a crash in
  `cudaGraphDestroy`). Matrix colourings are built before solver loops and
  V-cycles are recorded as CUDA graphs, device allocations and copies that
  still happen during a recording run in relaxed capture mode, and the
  error paths of graph recording no longer destroy graphs the driver
  already invalidated. Virtualised drivers had accepted these calls.

## [0.1.0] - 2026-12-03

First release: incompressible steady and transient flow on the GPU, running
OpenFOAM cases unchanged and matching OpenFOAM v1912 on the cavity,
pitzDaily and backwardFacingStep2D tutorials. On a 990k-cell laminar
pitzDaily, 100 SIMPLE iterations take 10.4 s on an A100, about 18x one
OpenFOAM core (`docs/solvers.md`). The license is PolyForm Noncommercial
1.0.0; commercial use needs the owner's approval (`COMMERCIAL.md`).

### Added

- Project foundations: CMake/CUDA build, CPU and CUDA CI, PolyForm
  Noncommercial license with commercial licensing terms, architecture and
  roadmap documents.
- Community and governance files: contributing guide, code of conduct,
  security policy, support guide, issue forms, pull request template,
  CODEOWNERS, Dependabot, release-note categories and PR title linting.
- Release workflow that publishes GitHub Releases from version tags, and
  maintainer docs for releasing and repository settings.
- Linear algebra (`vela::linalg`): OpenFOAM-layout LDU matrix with
  atomic-free row gathers, PCG, PBiCGStab, smoothSolver and GAMG, with
  multicolour DIC/DILU and Gauss-Seidel, using fvSolution names and
  OpenFOAM's residual normalisation.
- Finite-volume operators (`vela::fv`): device fields with OpenFOAM boundary
  conditions, fvMatrix, `fvc`/`fvm` grad (Gauss, least squares, cellLimited),
  div (upwind, linear, linearUpwind, LUST, TVD limiters), laplacian with
  non-orthogonal correction, ddt (Euler, backward) and sources, parsed from
  fvSchemes entries. See `docs/numerics.md`.
- OpenFOAM case I/O (`vela::io`): dictionary parser (`#include`,
  `$variables`, regex keys, `#includeEtc`), `constant/polyMesh` and field
  files in ASCII, binary and gzip, `controlDict`/`fvSchemes`/`fvSolution`
  and transport/turbulence properties, and writing time directories that
  OpenFOAM and ParaView read; CI job checking compatibility against a real
  OpenFOAM installation.
- Incompressible solvers `velaSimple` (SIMPLE/SIMPLEC, simpleFoam cases) and
  `velaPimple` (PISO/PIMPLE, pimpleFoam and pisoFoam cases) with Rhie-Chow
  flux interpolation, `ddtCorr`, `adjustPhi`, `fixedFluxPressure`,
  residual control, pressure reference, field and equation relaxation,
  adjustable time step and the controlDict write controls; laminar (Stokes)
  momentum transport. Results match OpenFOAM v1912 to printed precision on
  the cavity and laminar pitzDaily cases (see `docs/solvers.md`).
- k-epsilon turbulence model (`RASModel kEpsilon`) with `nutkWallFunction`,
  `epsilonWallFunction` and `kqRWallFunction`, for steady and transient
  runs. Matches OpenFOAM v1912 on the pitzDaily tutorials (see
  `docs/solvers.md`).
- k-omega SST turbulence model (`RASModel kOmegaSST`) with the meshWave wall
  distance and `omegaWallFunction`, for steady and transient runs. Matches
  OpenFOAM v1912 on pitzDaily (see `docs/solvers.md`).
- `nutUBlendedWallFunction` for both RAS models, validated against OpenFOAM
  on the `backwardFacingStep2D` tutorial (k-omega SST, LUST,
  symmetryPlane).
- GPU test workflow that builds on free GitHub runners and runs the tests on
  short-lived packet.ai GPU pods, with timeouts, a stall guard, guaranteed
  termination and a reaper for leftover pods.
- GPU test runs also time the solvers on OpenFOAM tutorial cases (laminar
  pitzDaily with velaSimple), with the meshes generated on the free build runner.

### Changed

- CUDA backend: device memory comes from the stream-ordered pool
  (`cudaMallocAsync`, memory kept for reuse) instead of `cudaMalloc`/`cudaFree`
  per field, and `parallel_sum`/`parallel_max` use a single reduction kernel
  with preallocated buffers instead of `thrust::transform_reduce`, which
  allocated temporary storage on every call. This removes a device
  synchronisation and allocation from every temporary field and reduction.
- GAMG follows OpenFOAM's algorithm more closely: one pairing pass per
  level in alternating directions (about 2x coarsening instead of 4x) and
  OpenFOAM's correction scaling with its Jacobi step. Pressure solves take
  40-60% fewer cycles (laminar pitzDaily, 1M cells: 49/41/44 instead of
  114/70/72 in the first three iterations; OpenFOAM 64/44/26).
- CUDA backend: GAMG V-cycles no longer wait for the host (the scaling
  factors stay on the device) and are replayed as CUDA graphs, one launch
  per cycle instead of about 15 per level. The GAMG solver computes the
  residual and its norm in one kernel.
- The solvers log the wall time of setup, iterations and writing before
  `End`; `VELA_PROFILE=1` adds a per-phase breakdown of wall time, kernel
  launches, graph launches, host-waiting reductions, host-device copies and
  allocations. `VELA_PROFILE=2` times every kernel, allocation and copy
  separately (waiting for the device after each) and logs the 60 most
  expensive, a substitute for Nsight Systems where it is unavailable. The
  table shows the maximum time per call too, waits for the device before each
  timed operation as well (so queued work is not charged to it), and lists
  GAMG work per level along with the host time of the coarsest-level inverse.
  `VELA_PROFILE=3` runs V-cycles without CUDA graphs so their kernels are
  timed individually.
- CUDA backend: freed device blocks are kept in a size-keyed cache and
  reused instead of going back to the stream-ordered pool, whose
  allocate/free pairs cost 100-300 us each on an A100 (about 260 per SIMPLE
  iteration).
- Fields and boundary conditions with uniform values (all temporaries in
  the solver loop) are filled on the device instead of being built on the
  host and copied, which removed about 170 host-to-device copies per SIMPLE
  iteration (4.5 MB per iteration at 12k cells, about 370 MB at 1M).
- The roadmap now plans 0.2 (speed for small and 2D meshes, function
  objects, more boundary conditions), 0.3 (more turbulence models, LES,
  multi-GPU) and later physics (`docs/roadmap.md`).
- The library version string comes from `project(VERSION)` in CMake.
- Each test has a time limit (`VELA_TEST_TIMEOUT`, 120 s), and
  `test_fv_div`'s oblique-step check runs 100 partially solved outer
  iterations instead of 400 fully solved ones (#10).

### Fixed

- Builds without zlib skip the compressed-file I/O test cases instead of
  failing them, and CMake says that `*.gz` case files are unsupported (#9).

[Unreleased]: https://github.com/OmarZaki96/VelaCFD/compare/v0.8.0...HEAD
[0.8.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/OmarZaki96/VelaCFD/releases/tag/v0.1.0
