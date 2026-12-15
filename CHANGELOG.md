# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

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

[Unreleased]: https://github.com/OmarZaki96/VelaCFD/compare/v0.6.0...HEAD
[0.6.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/OmarZaki96/VelaCFD/releases/tag/v0.1.0
