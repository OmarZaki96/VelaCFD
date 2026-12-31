# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.12.1] - 2026-12-31

### Highlights

- **The 0.12.0 known issues are fixed.** These ran without a warning and
  gave a different answer from the OpenFOAM version they are written for.
  Rerun them with 0.12.1:
  - A run that blows up now stops, as OpenFOAM does, instead of writing NaN
    fields. So does chemistry that diverges.
  - v2412/v2606 compressible and reacting solvers with MRF zones include the
    frame's pressure work in the energy equation (100 K in a fan case).
  - fireFoam walls with `externalWallHeatFluxTemperature` outside a
    pyrolysis region now heat up.
  - `select <name>;` in fvSchemes/fvSolution, `writeObjects` of vector
    fields, and decomposed expression functions (`sum`, `average`, ...).
  - Restarts: `fixedFluxPressure` walls, backward restarts from files
    without old levels, MRF face momentum, Crank-Nicolson on moving meshes,
    contact angles, fan jumps, transient solid displacement and many
    OpenFOAM 13/14 restarts.
  - Adaptive refinement with `backward` or Crank-Nicolson keeps both old
    levels, also of the turbulence fields.
  - OpenFOAM 13/14 relaxation factors, turbulence coefficients,
    `laplacianSchemes` names, fires, EDC and solid temperature constraints.
- **Crash fixed:** OpenFOAM 13/14 clouds with the radiation fvModel crashed
  at the first step. This came in during the 0.12.1 work and was never
  released.
- **Windows:** 0.12.0 had no Windows zip; 0.12.1 has one again.
- **Known issues:** more silent differences were found while 0.12.1 was
  being tested. None is new in 0.12.x. They are listed, with workarounds,
  in [docs/install.md](docs/install.md#known-issues-in-0121), and the fixes
  go into 0.13.

### Added

- `externalWallHeatFluxTemperature` with `qr` now runs in single-region OpenFOAM v2412/v2606 cases (buoyantSimpleFoam, buoyantPimpleFoam with P1 or fvDOM radiation). Before, Vela refused it outside multi-region cases. `qrRelaxation` and the written `qrPrevious` are followed, so restarts match too.
- OpenFOAM 13/14 fvModels and fvConstraints accept the earlier type names that OpenFOAM still accepts, such as `fixedTemperatureConstraint`, `fixedValueConstraint`, `explicitPorositySource`, `actuationDiskSource`, `rotorDiskSource` and `solidificationMeltingSource`.

### Fixed

- Adaptive refinement (`dynamicRefineFvMesh`) with a `backward` `ddt(U)`: the time step that changes the mesh now keeps both old levels of the velocity, as OpenFOAM does. It used to have only one and ran that step as the first step of a restart, so the velocity was a few percent off and different cells were refined afterwards. In decomposed runs the old level now also keeps its own values on the processor boundaries.
- Adaptive refinement with a backward ddt now keeps the old levels of the turbulence fields (k, epsilon, ...) too when the mesh changes: they ran a first-order step there (k about 4% off).
- When k, epsilon, omega or nuTilda goes negative and is clipped, faces of inletOutlet-type patches (inletOutlet, turbulentIntensityKineticEnergyInlet, turbulentMixingLengthDissipationRateInlet, ...) that were inflow at their last update now keep their inflow value, as in OpenFOAM v1912 and v2412. Vela clipped them too, which could change the turbulent viscosity on the inlet by several times on poor-quality meshes (TJunction on a jittered mesh with faceLimited gradients: k 18% off after three steps). OpenFOAM 13 and 14 cases are unchanged.
- v1912/v2412 dialects: when k, epsilon, omega or nuTilda is clipped (`bounding ...`), wedge, symmetry, symmetryPlane and partialSlip patch values are now taken again from the clipped cells, as OpenFOAM's assignment to those patches does. Vela kept the clipped old values, which moved later iterations (epsilon 5% off in one cell next to a wedge on an axisymmetric pitzDaily with cellLimited leastSquares gradients).
- `buoyantKEpsilon` reads `constant/g` in every solver, as in OpenFOAM v1912 to v2606. In solvers without a buoyancy term, such as `rhoPimpleFoam` and `reactingFoam`, its buoyancy production was silently zero.
- Radiation in buoyant reacting cases (OpenFOAM 13 and 14 `multicomponentFluid`) and in reactingParcelFoam
  takes the flame's heat release into the emission (`EhrrCoeff`), as OpenFOAM does. It was left out, which
  put the incident radiation of a small methane fire with `EhrrCoeff 0.2` 24% off.
- OpenFOAM 13 and 14 reacting cases with gravity use the heat capacity of the last thermodynamic update at
  heated walls, as OpenFOAM does, and not that of the species just solved.
- A run whose chemistry integration diverges in a cell now stops with an
  error, as OpenFOAM does. It continued with wrong results before: species
  lost, the temperature at its upper limit.
- Clouds in OpenFOAM v2412 and later cases now read three settings that were
  ignored before (an "unread keyword" notice only): `UrMax` of
  `standardWallInteraction` and `localInteraction` (a parcel rebounding on a
  moving wall slower than it is removed), `cumulative` of the `general` size
  distribution, and `RanzMarshall`'s `a`, `b`, `m`, `n` (Nu = a + b Re^m Pr^n;
  the coal tutorial's parcel temperatures were 7% off with other values).
- OpenFOAM 13/14 multicomponentFluid cases with clouds and the radiation fvModel (simplifiedSiwek, for example) no longer crash at the first time step.
- `codedFixedValue` and `codedMixed` now run their code when OpenFOAM does. OpenFOAM keeps the code in a condition of its own, so each step's momentum equation uses the values the code set at the end of the step before. Vela ran the code again for the new time, so a time-dependent coded inlet gave results up to 0.5% different from OpenFOAM's from the second step on.
- Coded function objects can read face fields on patches with `phi.boundaryField()[patchi]`, and their `Info` output is printed with the case's `writePrecision`, as in OpenFOAM.
- `decomposePar` in a v2412 case with a `codedFixedValue` or `codedMixed` condition no longer stops when OpenFOAM has not compiled the code in `dynamicCode/` first. It copies the condition and the solver compiles the code, as for a serial run.
- Combustion models read their coefficients from `combustionProperties` itself
  when there is no `<model>Coeffs` dictionary (they were ignored).
- Compressible solvers (`rhoPimpleFoam` and its family) with `CrankNicolson` on a moving mesh now write and read the face momentum's restart state, `rhoUf_0` and `ddtCorrDdt0(rhoUf)`, as OpenFOAM v1912 and v2412 do. A restart, from Vela's output or from OpenFOAM's, used to start that state afresh and departed silently from OpenFOAM's restart (U 1.2e-2 on a rotating AMI mixer); it now matches to 1e-10. Affected 0.7.0 to 0.12.0. `VELA_CN_RHOUF_RESTART=0` restores the old behaviour.
- OpenFOAM 13 `fluid` and `incompressibleVoF` with MRF zones restart from the written face momentum (`rhoUf`/`Uf`) and write it, as OpenFOAM 13 does: a restart was silently off by up to 3.5% in U.
- OpenFOAM 13 `fluid` on a moving mesh: the first step after a restart leaves the mesh flux out of `fvc::div(fvc::absolute(phi))`, as OpenFOAM 13 does (it was 2e-7 off).
- Contact angles with `limit alpha` (v1912, v2412 and OpenFOAM 13/14 VoF): a restart no longer clips the face values the condition is read with. OpenFOAM leaves them unclipped until the next evaluation, so the first restarted step was 1e-4 off without a warning.
- interFoam-family solvers with adaptive refinement keep a contact-angle wall's mapped gradient after each refinement, as OpenFOAM does. The solver rebuilt on the refined mesh recomputed it, so velocities near the contact line were up to 1e-2 off after one step with no warning (v1912 and v2412 cases).
- Contact-angle walls (`alphaContactAngle`, `constantAlphaContactAngle`, OpenFOAM 13/14 `contactAngle`) now take their snGrad from the stored gradient, as OpenFOAM's fixed-gradient condition does. With `limit alpha`, where the clip acts, the gradient VelaCFD wrote at the contact line was about a third too small, so a run restarted from VelaCFD's own files drifted from OpenFOAM's (2e-4 in capillaryRise) without a warning.
- Adaptive refinement (dynamicRefineFvMesh) with a CrankNicolson ddt now matches OpenFOAM: the step that refined the mesh ran as an Euler step (velocity about 40% off), and a run restarted at a time whose first step refines lost the restart's old levels. Restarting from a refined mesh with fieldAverage also no longer stops at the next refinement.
- Decomposed runs of v1912, OpenFOAM 13 and 14 cases: after a turbulence field
  is bounded, the processor boundaries keep the values from before (clipped)
  until the field's next evaluation, as in those versions, also across a
  restart. v2412 evaluates them at once.
- A decomposed restart of an OpenFOAM 13/14 case with moving non-conformal couples stitched the couples at `constant/polyMesh`'s points instead of the restart time's, so with `correctPhi no` the first restarted step started from wrongly mapped couple fluxes (velocity about 6e-5 off OpenFOAM's restart, 2e-3 with one outer corrector). The couples are now stitched at the start time's points, and the restart equals OpenFOAM 14's decomposed restart to round-off.
- OpenFOAM 13 and 14 cases with `meanVelocityForce` on several processors:
  the turbulence model, the kinetic energy and the pressure equation's
  time-derivative correction took updated velocities across the processor
  boundaries, where OpenFOAM keeps those of the last solve (`nut` 11% off
  next to the boundary in a coarse channel).
- `compressible::alphatJayatillekeWallFunction` in OpenFOAM 13 and 14 cases on
  several processors: the run stopped with an MPI error when a processor
  had no face on the wall.
- Decomposed restarts (all OpenFOAM versions) read the start-time files of fvOptions/fvModels/fvConstraints from each processor's own time directory, as OpenFOAM does: `meanVelocityForce` and `directionalPressureGradientExplicitSource` restarted from their initial pressure gradient (silently), and the start-time fields of atmospheric, mass-source and energy-source options were looked up in the case root.
- A run whose linear solve gives a residual that is not a number now stops with an error naming the field, as OpenFOAM stops with a floating-point exception. Before, a diverged run could write NaN fields and end normally (seen on a buoyantPimpleFoam hotRoom with flattened cells).
- GPU builds of twoPhaseEulerFoam: the Lamb virtual-mass coefficient no longer moves when the bubbles are close to spheres (aspect ratio 1 - SMALL). There, both differences in the formula cancel down to round-off, and a fused multiply-add on the GPU changed the result. Each product is now rounded on its own, as on the CPU and in OpenFOAM. In bubbleColumnDragG, U.water was about 4e-3 off OpenFOAM v1912 on the GPU.
- Expression boundary conditions, `PatchFunction1` expressions, `exprField` and expression fvOptions in decomposed runs: `sum`, `average`, `min`, `max`, `weightAverage`, `weightSum` and remote variables (`name{patch} = ...`) now reduce over every process, as OpenFOAM does. They used only each process's own faces, so OpenFOAM v1912's `TJunctionAverage` on 2 processes turned to NaN and other cases were silently wrong.
- `pos()`, `area()`, `face()` and the `weightAverage` weights in those expressions read the wrong faces on meshes with processor or cyclic patches (VelaCFD's face numbering moves coupled faces next to the internal faces). A decomposed channel wall condition of `pos().x()` was 14 % off.
- fieldMinMax in decomposed runs (OpenFOAM v1912 and v2412 cases): the file
  now has OpenFOAM's `processor` column after each location and the log says
  "on processor N"; processor patches are scanned with the neighbour cells'
  values as OpenFOAM does, so an extreme next to a lower-numbered processor
  is reported there, at the neighbour cell's centre; the log's cell numbers
  were wrong next to processor patches.
- fireFoam: walls with `externalWallHeatFluxTemperature` (or OpenFOAM 13 and
  14's `externalTemperature`) outside a pyrolysis region were never updated
  and kept their starting temperature. `qr` on such a wall was ignored too,
  and is now refused.
- fireFoam: walls with `externalWallHeatFluxTemperature` (or OpenFOAM 13 and
  14's `externalTemperature`) outside a pyrolysis region were never updated
  and kept their starting temperature.
- OpenFOAM 13 and 14 fires: an adjustable time step was limited twice per
  step, and `SIMPLErho`, density relaxation with several outer correctors
  and the species' `Final` relaxation factors were not followed.
- OpenFOAM 13 and 14 turbulence coefficients are read from the dictionaries
  those versions read. OpenFOAM 13 takes `Ck` and `Ce` and all k-omega SST
  coefficients from `LESCoeffs`/`RASCoeffs` or the `LES`/`RAS` dictionary, and
  ignores them in `<model>Coeffs`; Vela now does the same and says so.
- OpenFOAM 13 and 14 cases: `laplacianSchemes` entries that use those
  versions' own names (`laplacian(interpolate(nuEff),U)`,
  `laplacian(DEff,Yi)`, `laplacian(rhoRAtUf,p)`, ...) were not found, and the
  default scheme was used.
- OpenFOAM 13 and 14: dynamicKEqn and thermal wall functions used the
  viscosity of the previous step.
- Restarts keep the written value of `fixedFluxPressure` and `fixedFluxExtrapolatedPressure` patches, as OpenFOAM (v1912, v2412, 13) reads it back when the file gives both `value` and `gradient`. Vela recomputed it as cell + gradient/deltaCoeffs, which differs after a relaxed pressure solution: a steady restart drifted from the uninterrupted run (OpenFOAM 13 simpleRushtonMRF 3% after one step, 1% after five).
- The `pressure` function object now reads OpenFOAM v2412's `hydrostaticMode`
  (`none`, `add`, `subtract`, with `g` and `hRef` from the dictionary or from
  `constant/g` and `constant/hRef`) and the older `calcTotal`/`calcCoeff`
  switches. Before, they were ignored with an "unread keyword" notice, and the
  result had no hydrostatic part and the wrong name.
- OpenFOAM 13 and 14 cases that restart with `backward` time stepping from files without old time levels
  (`U_0`, `k_0`, ...), for example after switching from Euler, take the first step as Euler for those fields,
  as OpenFOAM does. Vela took it as backward for incompressible flow, species and turbulence, and the first
  step was wrong by up to the size of the fields.
- OpenFOAM 13/14 steady buoyant `fluid` cases now apply a `limitPressure` fvConstraint (p clipped after each pressure corrector, p_rgh from the clipped p), as OpenFOAM does; it was ignored without a warning. Factor limits (`minFactor`/`maxFactor`) count calculated p patches, as OpenFOAM 13/14 do.
- OpenFOAM 13/14 transient buoyant cases with an incompressible equation of state (Boussinesq, rhoConst, ...) keep the file's p at start, as OpenFOAM does; VelaCFD shifted p to the reference value as v1912's buoyantPimpleFoam does, which put a restart with flow 1e-4 off in T.
- OpenFOAM 13 and 14 `multicomponentFluid` cases with gravity and `heRhoThermo` diffuse the species with
  kappa/Cp (+ alphat), as OpenFOAM's unity-Lewis transport does. They used the viscosity, which put the
  pressure and the species of a small methane fire 4% off. `YiFinal` is used in the last outer corrector.
- OpenFOAM 13/14 compressible cases (fluid, multicomponentFluid, XiFluid, foamMultiRun fluid regions) restarted on a moving mesh with correctPhi now continue as OpenFOAM does: the first restarted step's divrhoU uses the flux as read (OpenFOAM marks the mesh moving only once it moves), correctPhi's Crank-Nicolson `ddt0(psi,pcorr)` state is read, and `rhoUf_0` is written from OpenFOAM's step on, one step later than before. A restarted piston was 0.6-0.9 K off OpenFOAM 13 in T, and OpenFOAM restarted from Vela's early `rhoUf_0` was 0.2 off in U. Affected 0.7.0-0.12.0 (`rhoUf_0` timing: 0.12.1 batch only). Gate: foundationCnRestart piston13, control `VELA_RESTART_DIVRHOU_ABSOLUTE=1`.
- `consistent yes` (SIMPLEC) in OpenFOAM 13 and 14 cases with gravity is applied to the p_rgh equation. It
  was ignored without a message. `transonic yes` with gravity, also ignored before, is now refused.
- OpenFOAM 13 and 14 cases with `meanVelocityForce`: the turbulence model
  took updated outflow values on `pressureInletOutletVelocity` patches (and
  updated neighbour cells across processor boundaries), where OpenFOAM keeps
  the values of the last solve.
- `nonUnityLewisEddyDiffusivity`: `Sct` in the model's own coefficient
  dictionary was ignored in OpenFOAM 13 cases.
- OpenFOAM 13/14 EDC combustion: version `v2016` limits its coefficients by
  `Ctau` and `Cgamma` as OpenFOAM 13 does; with several outer correctors each
  one integrates the chemistry from the temperature and species of the start of
  the time step; `outerCorrect no` is read.
- OpenFOAM 13/14 `externalTemperature` on a single-region fluid now combines `h`/`Ta` with `q` and `Q` as OpenFOAM does (flux Q/area + q, transfer coefficient h). VelaCFD 0.11 picked one of them and silently dropped `h` when `q` or `Q` was also given (wall T 10-20% off). Multi-region cases were not affected.
- OpenFOAM 13/14 single-region `externalTemperature` walls read `q` (and OpenFOAM 13's `h`) as Function1s of time, the form OpenFOAM writes them in (`{type uniform; value ...;}`). A restart or a decomposed case of such a wall stopped with "expected a value, found a dictionary".
- OpenFOAM 13 and 14 fires with `semiImplicit yes` or the `diffusion` model gave
  wrong results. The heat release is now evaluated after the species, as in
  OpenFOAM. In a pool fire, `k` was up to 56% off after six steps with
  `semiImplicit yes`, and 2% with `diffusion`.
- OpenFOAM 13 and 14 fires without `hydrostaticInitialisation` now start from
  `p_rgh = p - rho gh - pRef`, as OpenFOAM does. The `p_rgh` file was used as it is.
- `active no` in `combustionProperties` no longer turns the combustion off in
  OpenFOAM 13 and 14 cases, which have no such entry and keep burning.
- OpenFOAM 14 cases that give a combustion model's coefficients both in `<model>` and
  in `<model>Coeffs` now use `<model>`, as OpenFOAM does.
- OpenFOAM 13/14 solid regions: a temperature constraint (`fixedTemperature`) on a solid whose energy is `sensibleInternalEnergy` was silently not applied. The solid now keeps the constrained temperature, as OpenFOAM does.
- OpenFOAM 13/14 cases: `fvConstraints` is read from `system/` only and `fvModels` from `constant/` only, as OpenFOAM reads them. A file in the other directory, such as `constant/fvConstraints` in OpenFOAM's own verticalChannelSteady tutorial, was applied before; it is now listed as ignored.
- OpenFOAM 13/14 `vela decomposePar`: a Function1 in dictionary form (such as `uniformValue { type table; values ...; }`, the form OpenFOAM 13/14 write) is copied as read instead of being refused.
- OpenFOAM 13/14 `multicomponentFluid` with `sensibleInternalEnergy`: species
  diffusivity from Cp, pressure work with the species' convection scheme, and
  Cp/Cv of the last thermo correction, as in OpenFOAM 13.
- OpenFOAM 13/14 relaxation factors. Steady runs take `<name>Final`, which
  `default` or a pattern such as `".*"` also matches, before `<name>`, as
  OpenFOAM does (`U 0.9; ".*" 0.7;` relaxes U by 0.7). Transient runs take the
  `pFinal`, `p_rghFinal` and `rhoFinal` factors in the last pressure corrector
  of every outer corrector and `p`, `p_rgh` and `rho` in the others; they took
  the Final ones throughout the last outer corrector.
- fvOptions in OpenFOAM v2412 and later cases now read a `cellZones` list in
  their cell selection, as OpenFOAM does: it wins over `cellZone`, and several
  zones select the union of their cells. Before, Vela used `cellZone` only and
  applied the source to other cells without a warning. Zone name patterns are
  refused.
- `select <name>;` in `fvSchemes` and `fvSolution` (OpenFOAM v1912, v2412 and 13) now uses the named sub-dictionary in place of the file's top level, as OpenFOAM does. Before this, Vela ignored `select` and silently used the top-level schemes and solver settings (pitzDaily: k up to 98% off). OpenFOAM 14 dropped the keyword, and its cases keep reading the top level.
- Free-surface (`interfaceTrackingFvMesh`) restarts with a `backward` ddt: the `freeSurfaceVelocity` patch of `U_0` is read with a zero gradient, as OpenFOAM v1912 does. Before, a restart from Vela's own written files used `U`'s gradient there and drifted (contactAngleCavity mesh motion 9e-3 off after five steps; restarts from OpenFOAM's files were right). A restart without `U_0` no longer crashes.
- The ISAT table with the EDC combustion model and a fixed time step, in v1912
  and v2412 cases: each cell's reaction time is no longer a coordinate of the
  table, as in OpenFOAM. A few cells took another table decision before
  (species off by up to 3e-5 of their maximum).
- v1912 and v2412 chemistry tables (`tabulation { method ISAT; }`): with
  `adjustTimeStep yes` or local time stepping the last-listed specie of a
  retrieved record is returned as stored, as OpenFOAM does. Results changed
  only where that specie reacts.
- Jump cyclics (`porousBafflePressure`, `fan`, `fixedJump`, `uniformJump`) under a relaxed pressure (`relaxationFactors/fields/p`, simpleFoam and the compressible and buoyant solvers) now keep OpenFOAM's face values: v1912 and OpenFOAM 13/14 keep the blend of the old and new values, v2412/v2606 the plain cyclic interpolation without the jump. VelaCFD evaluated them with the jump, so a `surfaceFieldValue` on a filter baffle reported twice OpenFOAM v2412's pressure in a user's duct, with no warning (the cell fields were right). The owner patch also writes its current `jump`, as OpenFOAM does, instead of echoing the file's `jump uniform 0`.
- `limitVelocity` (fvOptions) now corrects U's boundary conditions after limiting, as OpenFOAM v1912 and v2412 do. Before, inletOutlet, flowRateInletVelocity and other faces that depend on the cells kept stale or clipped values, and the energy and turbulence equations used them. In a rhoSimpleFoam case where the limit was active, T was off by 20% of its range after 3 iterations. With OpenFOAM v2412 cases, boundary values are now limited for every cell selection, not only `selectionMode all`, and the log reports the counts as v2412 does. This affected every release since 0.3.0.
- Face-limited gradients (`faceLimited`, `faceMDLimited`) of the energy now skip patches whose temperature condition is mixed, such as an `inletOutlet` outlet, as OpenFOAM's `mixedEnergy` condition does (it does not count as fixing the value). Vela bounded the gradient with those patch values, which moved the temperature slightly (angledDuct on a merged-cell mesh with `faceLimited` gradients: 2e-6 after three steps).
- Two-phase solvers (interFoam family) restarted on a moving mesh with `correctPhi no`: the start-up flux correction now first sets the flux of every patch that fixes U from its evaluated value, with moving walls taking the written mesh flux, as OpenFOAM's correctUphiBCs does. The restarted run used the old wall fluxes and departed from OpenFOAM's restart (velocity by about 6% after one step on a rotating mixer); it now matches OpenFOAM v2412 to 1e-10.
- v2412/v2606 `rhoSimpleFoam`, `rhoPimpleFoam`, `sonicFoam` and the `reactingFoam` family with MRF zones add the frame's pressure work to the energy equation, `fvc::div(MRF.phi(), p)` with the `div(phiMRF,p)` scheme, as OpenFOAM v2412 does (v1912 and OpenFOAM 13/14 have no such term). VelaCFD left it out: in a user's compressible fan the temperature was up to 100 K off, and the v2412 `rhoPimpleFoam/RAS/mixerVessel2D` tutorial 1% off after 16 steps, with no warning. A missing `div(phiMRF,p)` entry now stops the run, as in OpenFOAM.
- `nonNewtonianIcoFoam` writes the viscosity the time step used, as OpenFOAM does (it corrects `nu` before the momentum equation). Before, the written `nu` came from the end of the step: 73% off in the offsetCylinder tutorial; the flow itself was right.
- A nut wall function whose `U` entry names another velocity field than the turbulence model's (OpenFOAM v1912/v2412 read it) is now refused; Vela used the model's velocity with only an unread-keyword notice.
- Decomposed OpenFOAM 13 and 14 cases with radiation can be continued from files that OpenFOAM wrote. They
  were refused with "a non-uniform emissivity" where a processor had no face of a wall or an opening.
- OpenFOAM 13/14 clouds: `liquidEvaporation` now reads `condensation yes`
  (the vapour flux may go negative, so drops grow in humid gas; it was
  always clamped at 0, leaving drops 3% too small in the gate case) and uses
  the liquid mole fraction in the surface vapour concentration.
  `localInteraction` entries that name a symmetry, wedge or cyclic patch now
  leave it with its own behaviour unless they give a matching `patchType`,
  as OpenFOAM 13/14 do (Vela applied the interaction; parcel velocities were
  up to 0.09 m/s off). A wrong `patchType` is refused.
- OpenFOAM 13/14 compressible cases with `consistent yes` (SIMPLEC) take the pressure laplacian's coefficient as the face field rhoRAtUf = interpolate(rho*rAtU), as OpenFOAM does: a harmonic laplacian scheme no longer applies there, and the scheme is looked up as laplacian(rhoRAtUf,p). Vela interpolated rho*rAtU harmonically (angledDuct with `default Gauss harmonic corrected` stopped on a negative temperature in the first step). v1912/v2412 are unchanged.
- OpenFOAM 13/14 cases: `decomposePar` writes a `scale` Function1 (and the `linearRamp`, `quadraticRamp`, `halfCosineRamp`, `quarterSineRamp` and `quarterCosineRamp` ramps, and constants given with a unit such as `1.12 [m^3/min]`) the way OpenFOAM 13 does, instead of refusing it, so the `aeratedStirredTankMRF` tutorial decomposes. Its other patch conditions now come out as OpenFOAM 13 writes them too: `rotatingWallVelocity` omega as a Function1 in rad/s, `MRFslip`/`MRFnoSlip` with their value, `prghPressure` with `rho`, and `omegaWallFunction` and the other momentum transport conditions written as read when no library that defines them is loaded.
- OpenFOAM 13/14 `fanPressureJump`: the owner reads the jump written at the restart time and Vela writes the current jump, as OpenFOAM does. Before, a restart started from the initial jump (TJunctionFan U 7% off after a restart).
- OpenFOAM 13 and 14 multiphaseEuler: the IATE diameter model now adds the phase-change sources named in the `sources` of `kappai.<phase>` (`interfacialGrowthInterfacialCurvature` for a phase change, `nucleationInterfacialCurvature` for wall boiling). They were ignored without a notice, so cases such as the wallBoilingIATE tutorial gave wrong bubble sizes once boiling started (3e-2 after one step from a boiling state; now 2e-9, OpenFOAM's own spread). A `sources` entry of another type is refused.
- OpenFOAM 13 and 14 cases with a `harmonic` laplacian scheme (for example `default Gauss harmonic corrected`) now give OpenFOAM's momentum equation: OpenFOAM interpolates the effective viscosity first and takes the laplacian of that face field, so the scheme's interpolation does not apply there (it is looked up as `laplacian(interpolate(nuEff),U)`). Vela applied the harmonic interpolation to the viscosity in the momentum equation, which changed results silently (pitzDailySteady: wrong by orders of magnitude on distorted meshes; cavity 0.2 %). Incompressible, compressible and VoF modules. v1912 and v2412 cases are unchanged.
- OpenFOAM 13 moving meshes with backward time stepping: the first step no longer crashes, and a restart now follows OpenFOAM 13's own restart, which keeps no old level of the mesh flux across a restart (Vela used the flux of the step before, 2% off near moving walls after one step). New gate `foundationMovingRestart`.
- OpenFOAM 13/14 cases with MRF zones restarted on several processors stopped with "cannot find file <time>/U": Vela read the MRF patch types from the case root instead of each processor's start time.
- OpenFOAM 13/14 incompressibleMultiphaseVoF cases whose `div(phi,alpha)` uses `interfaceCompression` are now refused with a clear message. OpenFOAM 13/14 stop on them (the scheme needs the two-phase solver's interface normal), while VelaCFD ran them as v1912's compression flux.
- OpenFOAM 13/14 incompressibleMultiphaseVoF restarts: the first step now takes the mixture density after the phase-fraction solve as its old-time density, as OpenFOAM 13/14 do on the first step of every run. VelaCFD used the start-of-step density, so a restarted moving flow was up to 3e-2 off OpenFOAM's restart without a warning.
- OpenFOAM 13/14 spray clouds restart from OpenFOAM's own output: VelaCFD asked for a `user` parcel field that OpenFOAM 13/14's SprayParcel does not have, and stopped. VelaCFD no longer writes that field for those cases, and it now writes OpenFOAM 13/14's `injector` value on new parcels (the injection model's index, where it wrote 1).
- OpenFOAM 13/14 `tractionDisplacement` reads `pressure` as a Function1 of time (for example a `table`), uniform over the patch, and reads back the dictionary form OpenFOAM writes; both were refused, so restarting any OpenFOAM 13 solidDisplacement case stopped.
- OpenFOAM 13 cases: `createBaffles` no longer rewrites the fields when its dictionary uses the `master`/`slave` spelling (OpenFOAM 13 leaves them alone unless `fields yes`), so baffle entries written in `0/` stay.
- OpenFOAM 13 cases: `pRefPoint` on a cell face now picks the cell OpenFOAM 13 picks (point-in-cell test), so the pressure level matches.
- OpenFOAM 13 `incompressibleFluid` with MRF zones keeps the face velocity `Uf` as OpenFOAM 13 does (and reads and writes `Uf`, `Uf_0`): with a backward time scheme results differed from the second step.
- A decomposed run with MRF zones no longer stops on restart with "cannot find file ./<time>/U".
- `pMin`/`pMax`/`pMinFactor`/`pMaxFactor`/`rhoMin`/`rhoMax` in `fvSolution` of an OpenFOAM 13 case now stop with a pointer to `system/fvConstraints`, as OpenFOAM 13 does, instead of being used silently.
- OpenFOAM 14 sixDoFRigidBodyMotion and rigidBodyMotion restarts now measure the body's point distances on the mesh of the start time, as OpenFOAM 14 does, instead of on the initial points. A restarted OpenFOAM 14 floating body was up to 2e-3 off in velocity after its first step; it now matches OpenFOAM 14's serial restart to 1e-11, serial and decomposed.
- OpenFOAM 14 cases whose `chemistryProperties` still has OpenFOAM 13's `chemistryType` use the ODE solver
  of the `ode` dictionary, as OpenFOAM 14 does. An `EulerImplicit` left there was used without a message.
- OpenFOAM 14 rigid-body meshes with the refiner (for example
  incompressibleVoF/floatingObject) no longer stop with "topoChange14: wrong
  weights" in decomposed runs: each body's and the exterior's point weights
  are now carried through each mesh change, and every processor takes its
  part of each list. A 2-processor run now equals the serial run.
- OpenFOAM 14 cases run with a legacy application (rhoPorousSimpleFoam, porousSimpleFoam, adjointShapeOptimisationFoam) now use OpenFOAM 14's thermophysical library forms (the equation of state's enthalpy term, for example with incompressiblePerfectGas) and its SMALL, as OpenFOAM 14 does. OpenFOAM 13 legacy applications now use OpenFOAM 13's SMALL too. Before, T was about 3e-5 off with incompressiblePerfectGas, without a notice.
- OpenFOAM 14's legacy compressible applications (rhoPorousSimpleFoam) use OpenFOAM 13's RAS turbulence forms, as OpenFOAM 14's own momentum transport library does. VelaCFD used v1912's, which left k 1% off in the wall corner cells of angledDuctImplicit without any notice; it now matches OpenFOAM 14 to 1e-11.
- OpenFOAM 14 XiFluid: the `equilibrium` flame wrinkling model with the Gulder XiEq left Xi at 1, so the flame burnt as if laminar; Xi now follows 1 + profile (XiEq - 1) with the Gulder XiEq, on cells and boundary faces, as in OpenFOAM 14.
- v2412 `overBuoyantPimpleDyMFoam` on more than one processor: the processor values of `p_rgh` that v2412 keeps from its solve now take the closed-domain pressure shifts, as v2412's field algebra gives them, and `rho = thermo.rho()` replaces the processor values the density kept from its overset solve. Before, the pressure drifted at every processor cut through hole cells (3.6 Pa in 5 steps of the movingBox tutorial on 4 processors, U 6e-3 off v2412) and the gravity flux differed across the cut. Introduced in 0.12.0.
- A field with an `overset` patch is solved as an asymmetric matrix, as OpenFOAM's overset solve makes it, so `DILU`, `PBiCG` and `PBiCGStab` are accepted for its pressure and `pcorr`. Fields without an overset patch on an overset mesh, such as `cellDisplacement`, keep their own matrix kind.
- `vela ... -parallel` handed MPI_Init an argument list without the closing null pointer, so MPI read past its end when recording the command line (a crash under AddressSanitizer, undefined behaviour otherwise). Present since 0.4.0.
- Decomposed OpenFOAM 13/14 cases on moving or refining meshes do not keep the processor values of `U` read at the start (or mapped after a refinement) past a mesh change, and held processor values are dropped when moving non-conformal couples are stitched again.
- Decomposed restarts with `meanVelocityForce` or `directionalPressureGradientExplicitSource` (all
  OpenFOAM versions) lost the saved pressure gradient: Vela looked for it in the case directory
  instead of the processor directories and started from zero. The processor values of `U` (OpenFOAM
  13/14) and of old-time fields (`U_0`, ...) are now also taken from the files.
- `residualControl` in the `PIMPLE` dictionary (`outerCorrectorResidualControl` in OpenFOAM 13 and 14 cases) now ends the outer iterations in all transient solvers. Fire, reacting, buoyant, spray, engine, premixed and several overset solvers ran all `nOuterCorrectors` and printed only a notice.
- reactingTwoPhaseEulerFoam/reactingMultiphaseEulerFoam (v1912, v2412,
  v2606): a population balance restart now checks that the size groups add
  to one after `renormalizeAtRestart`/`renormalize` and on the boundary faces
  too, as OpenFOAM does. A restart from a developed run whose outlet has
  backflow faces (every group 0 there) stops with OpenFOAM's message instead
  of running a case OpenFOAM refuses.
- Standalone `postProcess -func "grad(U)"`, `"mag(U)"` and the other field functions no longer stop with "field phi was not read" on a case without a flux file (for example the start time of a new case). OpenFOAM runs them there too.
- Decomposed v2412, v2606, OpenFOAM 13 and 14 runs no longer stop with an MPI error while reading fields when only some processes have processor patches without written values (e.g. a process joined to the others only through non-conformal or cyclicAMI couples): holding those values until the first evaluation is now done by every process.
- Decomposed runs where a processor has no face of the patch or zone
  concerned could stop with an MPI error or exchange the wrong values:
  `maxwellSlipU` with `thermalCreep` and `effectivenessHeatExchangerSource`.
- fireFoam pyrolysis regions now write the `gradient` of their `fixedIncidentRadiation` temperature patches, as OpenFOAM does, so a restart from VelaCFD's own output goes on from the same wall temperature. Before, the restart began with a zero gradient and the panel temperature drifted (1e-4 relative in the simplePMMApanel tutorial).
- `potentialFoam` (`-pRefCell`/`PotentialFlow` reference cell or point) picks one reference cell for the whole decomposed run, as OpenFOAM does, instead of one on each processor.
- The solvers write the radiation conditions `greyDiffusiveRadiation`, `wideBandDiffusiveRadiation`, `MarshakRadiation` and `MarshakRadiationFixedTemperature` with the `refValue`, `refGradient` and `valueFraction` the radiation solve set (and `source` in v2412 and v2606), as OpenFOAM does. Only the value was written.
- `compressible::alphatWallFunction` is written with `Prt` always in v1912 and only when it is not 0.85 in v2412 and v2606; `turbulentMixingLengthFrequencyInlet` and `turbulentMixingLengthDissipationRateInlet` with `phi` and `k`; `turbulentIntensityKineticEnergyInlet` without `U` or `phi` when they are the default names; and, in v1912 cases, `omegaWallFunction` with `blended` and `beta1` before its type, as OpenFOAM writes them.
- In v1912 cases the `wallHeatFlux` field is set on every patch that is not coupled, inlets and outlets included, as OpenFOAM v1912 does (v2412 and later set the walls only). It was zero there.
- rhoReactingBuoyantFoam (v1912 to v2606) no longer runs the model of `constant/radiationProperties` by
  itself: OpenFOAM's has radiation only through the `radiation` fvOption, which is now supported there.
- The `radiation` fvOption is evaluated after the energy equation has updated the wall temperatures, as in
  OpenFOAM. With heated walls the incident radiation was up to 1.6% off in reactingFoam.
- Restarts with the backward ddt scheme in reactingParcelFoam, coalChemistryFoam and the v1912/v2412 buoyant solvers no longer read `rho_0`: these solvers never read rho, so OpenFOAM takes the old density from the thermo. The species' `<specie>_0` files are now read and written for v1912/v2412 cases too (they were for OpenFOAM 13/14 only). Before, the first step after such a restart was wrong without a warning (reactingParcelFoam velocity 1% off in v1912, 50% in v2412).
- `SIMPLErho` in the `PIMPLE` dictionary of v1912 to v2606 cases only acts in the solvers that read it in OpenFOAM: `rhoPimpleFoam` and its variants, `rhoReactingFoam`, `reactingParcelFoam` and, in v2412 and v2606, `buoyantPimpleFoam`. `reactingFoam`, `XiFoam`, spray, coal and engine cases took the density from the continuity equation with it. `reactingParcelFoam` refused it and now runs with it.
- `vela reconstructPar` reassembles decomposed runs whose processor meshes were swapped by the OpenFOAM 13/14 `meshToMesh` topology changer: such time meshes carry no `boundaryProcAddressing` (OpenFOAM 13 writes none either), and reconstruction used to stop on the missing file.
- Adaptive refinement with a backward ddt, restarted at a time whose first step refines the mesh: the old levels read from the restart (`k_0`, `epsilon_0`, ...) were lost when the mesh changed, so that step was first order for them (k about 7% off).
- OpenFOAM 13/14 cases with the refiner topology changer and non-conformal couples on a mesh that doesn't move now follow OpenFOAM after a refinement: the face velocity `Uf` of the stitched faces is re-interpolated from `U`, as OpenFOAM's stitcher does. Before, the faces kept their values from before the change, and the run departed from OpenFOAM (about 2% in velocity on a test case) once refined cells reached a couple, in serial and decomposed runs alike. Moving meshes such as `rotatingCube` were not affected.
- OpenFOAM 13/14 refiner with non-conformal couples and kEpsilon or kOmegaSST wall functions: after each mesh change the rebuilt model re-applied OpenFOAM's start-of-run rule for the first old level of epsilon/omega, so cells next to the couple departed from OpenFOAM (epsilon up to 55% after one change). The mapped old level is now kept, as OpenFOAM does; results match OpenFOAM 13 to 1e-11.
- `displacementSBRStress` mesh motion restarts as OpenFOAM v1912 and 13 do: the cellMotion patches of `cellDisplacement` start from the values written at the restart time, which the first step's explicit gradient sees (Vela started them at zero). OpenFOAM 13 SnakeRiverCanyon (moveDynamicMesh) restarted with its mesh up to 39 m off after one step.
- v1912 cases: the scalarTransport function object reads its field's old time level (`s_0`) on a restart and writes it, as OpenFOAM v1912 does. A backward restart no longer drops the old-old level (pisoFoam LES pitzDaily's `s` was 5.6e-2 off after a restart).
- OpenFOAM 13/14 `shockFluid` on more than one processor with the `meshToMesh` topology changer: after a swap the density's processor values stayed at their own cells' values, so every later step's flux at the processor cut was off (U 6e-2, p 24 Pa in the gate case, growing). The density now takes its neighbours' values once it is solved, as in OpenFOAM. Affected 0.11.0 to 0.12. `VELA_RHO_CENTRAL_HELD_RHO=1` restores the old behaviour for the gate's control.
- `interpolationSchemes { default skewCorrected linear; }` (or any default other than linear) is refused by the interFoam family, and skewCorrected linear by the compressible and buoyant solvers. They interpolate linearly, and on a skewed mesh OpenFOAM's skew correction moves damBreak by order one and hotRoom's velocity by 1 to 20 percent. The incompressible solvers still apply it.
- OpenFOAM 13 and 14 cases with `interpolationSchemes { default skewCorrected linear; }` are refused by name: OpenFOAM also skew-corrects the viscous stress's interpolations there, which Vela does not (cavity on a jittered mesh: 14 % off).
- `snappyHexMesh` curvature refinement keeps OpenFOAM's levels when a ray between two cell centres hits more than one surface. OpenFOAM sorts the hits (by position from v2412 on, by normal in v1912 and OpenFOAM 13/14) and reorders their levels in place, so a hit can take another hit's level. Vela now does the same. Before, a cell next to a surface with a lower level could be refined once more than in OpenFOAM, in serial and in parallel.
- `snappyHexMesh` (v2412 and later) refines for curvature by radius as well as by angle when any surface has a `curvatureLevel`. Two surface hits whose radius of curvature is below the cell size now mark the cell, as OpenFOAM's `highCurvature` does. Before, only the angle test ran, so too few cells were refined (and none at `resolveFeatureAngle 180`).
- `snappyHexMesh` tests free-standing baffles for planarity with each surface's own normal. A searchableBox, searchableCylinder or other analytic surface used to get a sphere's normal there, so baffles next to it could be merged when OpenFOAM keeps them. This affected serial and parallel runs with zoned surfaces.
- snappyHexMesh (OpenFOAM 13/14): layers next to an internal faceZone now
  match OpenFOAM 13. The layer shrinker took the zone's baffle pairs in the
  wrong orientation, so after a zero error reduction it grew the bad region
  from the wrong cell and moved other points. The printed layer thickness
  after the baffles are merged back, and the `wrongFaces` set format, also
  follow OpenFOAM 13 now.
- snappyHexMesh (OpenFOAM 14): points restored after merged patch faces are
  undone now get point level -1 in `pointLevel`, as OpenFOAM 14 writes them
  (its hexRef8 no longer restores stored levels). The OpenFOAM 14 log also
  has its extra blank lines before the distributor and mesh mover lines.
- `snappyHexMesh -parallel` now prints its notice when the balancing merges the copies of a hanging point where processors met only along an edge (OpenFOAM keeps such copies apart, so the mesh has a few points fewer). Before, the notice was dropped and the run looked identical to OpenFOAM's.
- snappyHexMesh now also removes decomposePar's compressed `*ProcAddressing.gz` files when it
  writes a processor mesh, as OpenFOAM does; before, stale addressing was left beside the new mesh
  in cases with `writeCompression on`.
- solarLoad with a fixed sun direction (sunDirConstant) takes the fair-weather irradiance from the calendar at time 0, as every OpenFOAM release does; runs from a later start time used that time.
- v2412/v2606 solarLoad with a given sunDirection: the sky and ground terms treat every face as a vertical wall, as v2412 does (its gridUp stays zero then).
- Transient `solidDisplacementFoam` and OpenFOAM 13/14 `solidDisplacement` restarts (d2dt2 Euler) keep the velocity: `D_0` is written once D has an old-old level and read back at a restart, as OpenFOAM does. Vela wrote no `D_0` and started both old levels from D, so a restarted run was silently wrong (v1912 plateHole 42% off after four steps).
- `solidEquilibriumDisplacementFoam` restarts start with a zero displacement correction and a zero explicit correction stress, as OpenFOAM does. Before, Vela started the correction from the restart's displacement, which is only right when starting from rest: a restarted beamEndLoad was up to 3x off in stress. Runs from rest were not affected.
- v2412 `solidFoam` on a moving mesh restarts from the points written at the start time: the solid's mesh geometry was built from constant/polyMesh, so the first motion solve and energy equation after a restart used the wrong cells (movingCone restarted halfway was 8 K, 3.4%, off at the end).
- Fire, reacting, buoyant and spray cases in the v1912 to v2606 formats: on the last outer iteration a specie is relaxed with its `<specie>Final` factor, or not at all without one. Its normal factor was used there.
- Decomposed OpenFOAM 13/14 runs with moving non-conformal couples that stay inside each processor (or mapped walls, such as notchedRoller) keep the processor values that fields hold across a new stitch, as OpenFOAM does; only a stitch that changes the processor faces drops them.
- A run now stops with an error when a solution, a Courant number or a
  temperature becomes NaN or infinite, as OpenFOAM does. It went on to the end
  before, and in runs with janaf thermo the upper temperature limit hid the
  NaN. `FOAM_SIGFPE=false` keeps going, as in OpenFOAM v1912 to v2606.
- Reacting cases now stop at input that OpenFOAM stops at, and that was
  accepted before: no species in a cell or at an inlet, mass fraction fields with
  units, `Tlow`, `Tcommon` and `Thigh` out of order, zero Troe temperatures,
  zero table settings, `alphatWallFunction` with `Prt 0`, and unbalanced reactions
  in OpenFOAM 13 and 14 cases. OpenFOAM 14 cases also stop when the mass fractions
  at the start add up to less than 0.999 or more than 1.001.
- OpenFOAM 13 and 14 cases that start with zero `epsilon` or `omega` raise it to
  the limit given by `nutMaxCoeff`, as OpenFOAM does. It was replaced by an
  average of the neighbouring cells, which is v1912's rule.
- Tensor and symmTensor components are no longer reached by indexing past the first member (undefined behaviour). With clang at -O2 (for example a RelWithDebInfo build) this dropped writes in the symmetryPlane condition for tensor fields, so the Maxwell stress on a symmetry plane came out wrong. Default Release builds and gcc builds gave the right result and are unchanged bit for bit.
- OpenFOAM 13/14 cases with a topology changer (the refiner, meshToMesh) and `correctPhi no` now follow OpenFOAM, which corrects the flux after every topology change anyway and keeps `rAU` and `divrhoU`. Before, Vela skipped that correction: a refined dam break took a different mesh history from the second step, and a compressible `fluid` case with meshToMesh was 0.75 K off OpenFOAM 13 after the first swap. This also covers XiFluid and `fluid` regions in foamMultiRun.
- OpenFOAM 13/14 `timeVaryingMappedFixedValue` `dataDir`, `sample` and `fieldTable` were ignored, so Vela read the default `constant/boundaryData/<patch>/<time>/<field>` (or failed to find it). They are now honoured (`$FOAM_CASE` expanded). OpenFOAM v2412's `filterRadius`/`filterSweeps` filter and `sampleFormat` surface samples are refused instead of ignored.
- Solvers stop, as OpenFOAM does, when U, p, p_rgh, k, epsilon, omega, nut or nuTilda is written with the wrong dimensions, or when a Newtonian `nu` has the wrong dimensions or is negative. These ran on silently before.
- A case that has both `turbulenceProperties` and `momentumTransport` (or both `transportProperties` and `physicalProperties`) reads the file of its own OpenFOAM version, with a notice naming the file left over. Vela used to read the Foundation file in an ESI case.
- Misspelt schemes, turbulence models, linear solvers, preconditioners and boundary condition types name the file entry and suggest the closest names, instead of listing every supported name. A patch entry that is missing names its field file and patch.
- interFoam-family solvers warn once when a fixed time step gives an interface Courant number above 5.
- `writeInterval` below 1 with `writeControl timeStep` stops, as in OpenFOAM (Vela wrote every step). A misspelt `writeControl`, `startFrom` or ddt scheme, and U, p, k, epsilon, omega or nut written with the wrong field class, say what to write.
- `scalarTransport` takes its time scheme from `ddt(<field>)` (and `ddt(rho,<field>)`), and its gradient from `grad(<field>)`, as every OpenFOAM version does; it used the `schemesField`'s `ddt(U)`, so a `ddt(s) Euler` entry next to a Crank-Nicolson default was ignored (s 6e-4 off). `energyTransport` reads `ddt(rhoCp,T)`.
- `scalarTransport` with Crank-Nicolson writes and reads `ddt0(<field>)` (v2412/v2606: written before the object executes, as OpenFOAM writes it) and, in v1912, `<field>_0`: restarts were 5e-3 away from OpenFOAM's.
- A linear solver, preconditioner or smoother that does not suit the matrix (DILU or PBiCG for a symmetric matrix such as p, PCG, DIC or FDIC for an asymmetric one) stops with OpenFOAM's message instead of running.
- A solution that blows up (a residual that is not a finite number) stops with a message instead of running on and writing NaN fields, where OpenFOAM stops with a floating point exception.
- `vorticity`, `enstrophy` and `LambVector` take the gradient scheme of `curl(U)`, as `fvc::curl` does in every OpenFOAM version, instead of `grad(U)`: with a limited `grad(U)` vorticity was 1.8 times off near walls.
- `kinematicParcelFoam` evolved its cloud as if no time step were a write time: its cloud functions (`particlePostProcessing` and the others that write at write times) wrote nothing, and the `WeberNumber` field `We` was not written.
- v1912's `patchPostProcessing` cloud function in a v2412 or v2606 case stops, with a pointer to `particlePostProcessing`, as OpenFOAM v2412 stops ("Unknown cloudFunctionObject type"); VelaCFD used to run it.
- A `symmetryPlane` patch that is not planar stops `blockMesh` and every solver with a message naming the patch, as in every OpenFOAM version; VelaCFD used to run on.
- A decomposed `kOmegaSST` run in which a processor holds no face of the `omegaWallFunction` patches could stop with an MPI error (`MPI_ERR_TRUNCATE`) in its first iteration: that processor skipped an exchange of omega's processor values that the others made.
- mixtureKEpsilon on v1912/v2412 cases reads the bubble-induced turbulence coefficient `Cp` and `Cmu` (in Ct2) from the gas phase's dictionary, as OpenFOAM does, instead of the liquid's.
- reactingMultiphaseEulerFoam (v1912/v2412) writes the `alphas` field (the phase-index sum OpenFOAM writes).
- mixtureKEpsilon on v1912/v2412 restarts reads the written `Ct2` back, as OpenFOAM does (it was computed afresh, 1e-3 off a step after the restart).
- A 3D thermal baffle region (`thermalBaffle`) of a v2412 or later case now writes its heat source `Q` with its other fields and reads it back, as v2412 does, so a restart keeps the heat source. Before, the restarted baffle had none (circuitBoardCooling: baffle temperature 28% off).
- PDRFoam reads its obstacle fields (betav, Lobs, CT, Nv, nsv) from the time directory that holds the mesh, as OpenFOAM does, so a restart from a later time runs instead of stopping.
- Species without a field file take `Ydefault` from the start time, then constant/, then 0/ (v1912, v2412, v2606), so a TDAC restart, which writes neither the inactive species nor Ydefault, runs instead of stopping. OpenFOAM 13 and 14 still read it from the start time only.
- v2412 and v2606 cases: the dissipation rate that `turbulenceFields`, `proudmanAcousticPower` and particle dispersion get from a k-omega or LES model follows those versions. From omega it is 0.09 k omega whatever `betaStar` is, and in LES models `Ce` comes from the `LES` dictionary, not from `<model>Coeffs`, also in the k equation of `kEqn`. `turbulenceFields` now writes epsilon and omega of `kEqn` and `dynamicKEqn`.
- OpenFOAM v2412 Euler-Euler cases: Moraga lift clamps Re and Sr to their ranges (v1912's
  min-then-max order pinned both to the upper bounds); twoPhaseEulerFoam and
  reactingTwoPhaseEulerFoam with Crank-Nicolson and alpha sub-cycles keep alpha's old-old level
  across the sub-cycles, as v2412's subCycleField does (the run drifted by 3e-2 within 4 steps);
  reactingMultiphaseEulerFoam with alpha sub-cycles and several outer correctors starts each later
  corrector's first sub-cycle from the solution before the phase-fraction clamp.
- v2412/v2606 restarts with externalWallHeatFluxTemperature: the condition starts from the refValue, refGradient and valueFraction the restart time holds (v2412's relaxation blends with them; VelaCFD started as from scratch, silently), and reads the Q, q and h that OpenFOAM writes as Function1s ("constant 5"), which were refused.
- v2412 cases: `PIMPLE/finalOnLastPimpleIterOnly` now holds in every PIMPLE solver (rhoPimpleFoam, buoyantPimpleFoam, interFoam and the other VoF solvers, the Euler solvers, ...), as in v2412's pimpleControl. Before, only pimpleFoam honoured it: the others took the pressure's Final solver settings at the end of every outer iteration, and rhoPimpleFoam with 3 outer correctors was 3e-3 off v2412, without a notice.
- OpenFOAM v2412 jump conditions: `minJump` (the jump is clamped to at least it) and `relax` (fan and porousBafflePressure relax their jump towards the time step's first one, and write `jump` and `jump0` for a restart) were ignored. The v2412 fan `mode` (velocity, uniformVelocity, volumeFlowRate, nonDimensional with `rpm` and `dm` as functions of time) was ignored too, so v2412's nonDimensional and volumeFlowRate fans ran with v1912's per-face velocity rule. All now follow v2412; v1912 and OpenFOAM 13/14 cases are unchanged. Vector jump conditions with `minJump` are refused.
- v2412 LES cases now take `Ce` from the `LES` dictionary, as v2412 does, instead of from `<model>Coeffs`, which v2412 does not read. Before this, a Smagorinsky case with `SmagorinskyCoeffs { Ce 1.1; }` was 2% off v2412 in nut, and an `LES { Ce ...; }` entry was ignored with a notice. v1912 and OpenFOAM 13/14 cases keep reading it from `<model>Coeffs`.
- v2412 cases: `PIMPLE/ddtCorr false` now drops the ddtCorr flux in pimpleFoam and kinematicParcelFoam, as v2412 does (before, Vela kept it and only listed the keyword as unread; pressure was 7e-3 to 0.1 off). `frozenFlow` now holds in icoReactingMultiphaseInterFoam (only species and temperature are solved), as in v2412.
- v2412 and v2606 cases: the y+ of `nutkWallFunction` and `nutUWallFunction` walls below the laminar limit, and of `nutLowReWallFunction` walls, follows those versions. Thermal wall functions such as `alphatJayatillekeWallFunction` use it.
- v2412/v2606 chtMultiRegionFoam: solid regions now relax their energy equation with the factor of `h` on the final outer corrector too, as v2412 does (it relaxes before it marks the final corrector). VelaCFD left the final corrector unrelaxed, so with one outer corrector a solid's `relaxationFactors` were silently ignored (reverseBurner: solid T 1.3 K off after 5 steps).
- v2412 SpalartAllmaras now applies the trip term when `ft2 true` (with `Ct3`, `Ct4`). Before this, Vela ignored the switch with an "unread keyword" notice, and nuTilda was about 3% off v2412 after three iterations. v1912 and OpenFOAM 13/14 have no such term.
- In v2412 and v2606 cases the solvers write `externalWallHeatFluxTemperature` (`h` and `Ta` as `constant <value>`, wall layers as `List<scalar>`) and the `nutkWallFunction`, `nutUWallFunction`, `epsilonWallFunction` and `omegaWallFunction` conditions (with their `blending`) as OpenFOAM does, and read `constant <value>` back on a restart.
- A compressible or buoyant run with `backward` time stepping restarted from a run of a single time step starts `dpdt` from `p_0`, as OpenFOAM's `createDpdt.H` does. It started from zero, which put the first restarted step up to 6% off OpenFOAM.
- The `forces` function object pads its column names to the file's column width (`writePrecision` + 8), as OpenFOAM v2412 and v2606 do.
- OpenFOAM v2606 `speciesSorption` `allowDesorption false` (the adsorption rate is kept non-negative) was ignored. Sorption conditions now write `mass` and `dfldp` as `uniform` when all faces agree, as OpenFOAM does.
- v2606 multi-material solids (`pureZoneMixture`, solidFoam) in decomposed runs: anisotropic solids read past the end of an array on processor faces and usually stopped with a thermo error. Isotropic ones ran but gave the serial answer, which OpenFOAM v2606's own decomposed run does not: v2606 takes a processor face's properties from its own cell's material. Both now match v2606's decomposed run (4% of the temperature rise apart on the gate case).
- multiphaseInterFoam, interIsoFoam and the other VOF solvers that keep their own field output write the Crank-Nicolson state `ddt0(rho,U)` at write times, and multiphaseInterFoam reads it back on a restart, as OpenFOAM does. A restart with a Crank-Nicolson `ddt(rho,U)` used to start the scheme again, with different results and no warning.
- `writeObjects` skipped vector fields such as U (with a notice calling them "not a field of this run") and wrote every field it did write with `calculated` conditions; it now writes vector fields too, and a field read at the start keeps that file's boundary conditions, as OpenFOAM writes them.
- Decomposed runs where a process has no processor patch and is joined to the others only through cyclicAMI patches (v2412's laplacianFoam implicitAMI-nonblocking on 4 processors, say) no longer stop at the first write with an MPI error ("message truncated"): writing the fields exchanges cell values with every process, and that process skipped the exchange, so the others could also receive the wrong values.

## [0.12.0] - 2026-12-30

### Highlights

- **Wrong results fixed.** These cases ran without a warning and gave a
  different answer from the OpenFOAM version they are written for. Rerun
  them with 0.12.0:
  - **The 0.11.0 known issues:** OpenFOAM 13/14 Crank-Nicolson in
    compressible and buoyant cases (up to 1e-1), and k-epsilon and k-omega
    SST next to processor boundaries.
  - **Restarts:** OpenFOAM 13/14 XiFluid (up to 5e-2), species and unburnt
    energy, drift-flux, clouds, decomposed particles and heat-transfer cases.
  - **Lost in an earlier merge, now restored:** DPMFoam/MPPICFoam pressure
    relaxation (carrier velocity up to 100% off) and `Gauss pointLinear`
    gradients on moving meshes. The v2412 cavity function objects,
    floatingObject and DPM across cyclicAMI are back too.
  - **Parallel runs:** OpenFOAM 13/14 films, OpenFOAM 14 zonal solids and
    `patchCellsSource` on processor faces; v1912 view factors in parallel;
    moving region couples (notchedRoller, up to 0.14 in U).
  - **GPU builds:** cloud kernels put parcels in the wrong cell (DPMFoam
    155% off). rhoCentralFoam outlets, the TVD limiter (limitedLinear-type
    schemes, overset about 1%) and fieldAverage now round as the CPU does.
    The CPU and GPU packages agree within round-off on these.
- **Crashes fixed:** heap corruption in function objects on meshes with
  cyclic or processor patches (OpenFOAM 13 channel395); decomposed
  kOmegaSST when a processor has no wall faces; the OpenFOAM 14 rigid body
  with the refiner on several processors; a use-after-free at the end of
  runs with Laplacian mesh motion.
- **New:**
  - `snappyHexMesh -parallel` meshes on each processor, as OpenFOAM does.
  - MRF zones with a cyclicAMI rotating interface.
  - Decomposed moving couples and OpenFOAM 14 movers.
  - OpenFOAM 13 and 14 ISAT table decisions.
  - OpenFOAM 14 hotWire (solidElectricalConduction) and zonal solids.
  - v2606 kinematicThinFilmIBM in decomposed runs.
  - Multi-region `vela polyHexcoreMesh`.
- **Speed and memory:** lower solver memory per cell on GPU builds, with a
  memory report; interIsoFoam's isoAdvector step and the Laplacian mesh
  motion run on the device; per-processor overset search.
- **Toward 1.0:** [docs/roadmap.md](docs/roadmap.md#10) lists what 1.0
  needs. [docs/stability.md](docs/stability.md) says which settings,
  variables and commands are stable and which are experimental.
  [docs/maintainers/silent-results.md](docs/maintainers/silent-results.md)
  records the silent wrong results found after each release.

### Known issues

0.12.0 still has silent wrong results that were found too late for it. The
fixes are written and go into 0.12.1, which follows shortly. The full list,
with workarounds, is in
[docs/install.md](docs/install.md#known-issues-in-0120). The ones most likely
to matter:

- A run that blows up keeps going with NaN fields, where OpenFOAM stops.
- v2412/v2606 compressible and reacting solvers with MRF zones leave out the
  MRF pressure-work term in the energy equation (100 K off in a fan case).
- fireFoam walls with `externalWallHeatFluxTemperature` outside a pyrolysis
  region keep their starting temperature.
- Restarts with `fixedFluxPressure` walls, transient solid displacement,
  and many OpenFOAM 13/14 restarts differ from an uninterrupted run.
- `select <name>;` in fvSchemes/fvSolution is ignored.

### Added

- AMIWeights `writeFields true` in decomposed runs (v2412+): the weight sums
  of the whole patch written by the master, the processors' patch points
  merged as v2412's PatchTools::gatherAndMerge merges them. The propeller
  tutorial's decomposed AMIWeights files have v2606's geometry, point for
  point.
- applyBoundaryLayer works on meshes with cyclic patches and, on OpenFOAM v2412 and later cases, with the exactDistance wall distance (the NACA4412 LES tutorial now runs with only VelaCFD); `0/U` is written without the file's macro entries, as OpenFOAM writes it.
- checkMesh takes `-writeAllSurfaceFields` on OpenFOAM v2606 cases (face_nonOrthoAngle, face_faceWeight, face_skewness, face_cellVolumeRatio, face_minPyrVolume) and writes v2606's faceWeight and minPyrVolume cell fields there (the skewnessCavity tutorial's checkMesh step now runs with only VelaCFD).
- `vela checkMesh -meshQuality` checks the mesh against `system/meshQualityDict` (v1912, v2412, OpenFOAM 13 and 14 forms) and writes the faces in error to the `meshQualityFaces` set, as OpenFOAM does.
- OpenFOAM 13 and 14 `transformPoints -rotateFields` rotates the start time's volume and surface fields.
- `vela checkMesh -region <name>` checks a region's mesh in v1912, v2412, OpenFOAM 13 and OpenFOAM 14 cases, with each version's log, sets and `-writeFields` output.
- `vela checkMesh -writeSets vtk` writes each face and cell set it makes as a surface under `postProcessing/<instance>/<set>/`, byte-identical to v2412.
- `vela checkMesh -writeSurfaces`, `-nonOrthThreshold` and `-skewThreshold` in OpenFOAM 13/14 cases: the face and cell sets are written as OpenFOAM 13/14's legacy vtk surfaces under `postProcessing/checkMesh/<instance>/`, byte-identical.
- Multi-region cases without fluid regions (the jouleHeatingSolid tutorial of OpenFOAM v1912, v2412 and v2606) now run the function objects of their solid regions, and `sets` function objects run in solid regions. They can sample the jouleHeatingSource fields `jouleHeatingSource:V` and `jouleHeatingSource:sigma`, and they write to `postProcessing/<name>/<region>/<time>` as OpenFOAM does. Before, these function objects were skipped with a notice.
- `vela reconstructPar` reconstructs v2412/v2606 point fields with a `codedFixedValue` patch (it refused them), and `vela decomposePar` no longer refuses a coded patch field whose library is not compiled yet: OpenFOAM compiles it there, and Vela says in a notice that its log leaves wmake's output out. `XiDyMFoam` `oscillatingCylinder` now runs decomposed (within OpenFOAM's own decomposed spread).
- Coded code can make, store and find a `uniformDimensionedScalarField` in the run's registry (`mesh().thisDb()`, `Time::constant()`, `lookupObjectRef`), as v2412's mesh/blockMesh/pipe tutorial does.
- OpenFOAM v2412's cpuCabinet tutorial runs its own Allrun with VelaCFD alone and matches v2412: `topoSet` `searchableSurfaceToCell` (box, sphere and cylinder), `reconstructParMesh -allRegions` and `-region` on v2412 cases, `splitMeshRegions -parallel` with a controlDict that includes files, and decomposed multi-region runs whose undecomposed case has no time directory.
- `vela createBaffles` turns internal faces into more than one master/slave
  pair (master2/slave2, ...), as v2412 does for a cyclicACMI baffle with its
  non-overlap patches (the damBreakLeakage tutorial's form): the extra
  faces, the conversion count, the ACMI's AMI log and its fields' zero
  value. Gate `createBaffles2412` step acmi. (damBreakLeakage itself uses a
  coded scale, which v2412 compiles with wmake: still refused.)
- `vela createBaffles` with controlDict `libs (thermalBaffleModels)` writes
  `thermalBaffle1D` and `thermalBaffle` patch fields in OpenFOAM's own form,
  extrudes the 3-D baffle's region mesh (with v2412's mapped offsets), and
  writes wall functions in their library form, so circuitBoardCooling runs
  from its own Allrun. The v1912 log now matches v1912's.
- `vela checkMesh` on v2412-or-later meshes with cyclicACMI couples (AMI built and logged as the mesh is read, checks on the coverage-scaled areas); `vela createPatch` places new patches as v2606 does (before the first empty or processor patch) and keeps the empty ones it made. mesh/createPatch/TJunctionSwitching_createPatch (v2606) runs with only Vela: mesh and logs identical. Gate createPatchAcmi2606.
- `createPatch -parallel` (v1912/v2412 and OpenFOAM 13/14 forms) works on each processor mesh as OpenFOAM's decomposed createPatch does: new patches go before the processor patches, a patch is removed only when it is empty on every processor, OpenFOAM 13/14 reorder the processor patches by walking them, and the processors' addressing files are removed when the mesh is changed in place. It was refused.
- `vela createZeroDirectory` runs without an OpenFOAM installation: when
  `$WM_PROJECT_DIR` has no case set-up templates (and no `-templateDir` is
  given), it uses VelaCFD's own templates with the same settings, so the
  v1912 and v2412 createZeroDirectory tutorials write the same 0/ files.
- `vela decomposePar` on OpenFOAM v2412 cases writes `scale`, `sine`, `cosine`, `square` and ramp Function1 entries (for example in `uniformFixedValue`) in v2412's written form, nested ones included, instead of refusing them. This lets the v2412 potentialFreeSurfaceFoam oscillatingBox tutorial run decomposed.
- `vela decomposePar` decomposes v2412/v2606 cases with cyclicACMI patches, including a time-varying `scale` (the damBreakLeakage tutorial). These were refused before. decomposePar leaves out OpenFOAM's AMI weight-sum log lines and says so in a notice. The interFoam ACMI scale gate has a 2-processor case that matches OpenFOAM v2412.
- rhoPimpleAdiabaticFoam runs decomposed (`-parallel`). Its flux correction now reads the old velocity across processor boundaries, where before the solver refused decomposed cases. The `adiabatic` gate also runs rutlandVortex2D on 2 processors against OpenFOAM's serial result.
- The `interfaceHeight` function object (v2006 and later) runs in decomposed runs. Each processor samples its own part of the line, and the heights are reduced across processors. The `interfaceHeightV2412` gate also runs its case on 4 processors.
- Jump cyclics (porousBafflePressure, fan, fanPressureJump, uniformJump) run in decomposed cases when each baffle stays whole on one processor, as decomposePar usually leaves it; the patch sums of `uniformJump` and fan curves are taken over all processes. Baffles split into processorCyclic patches are still refused. damBreakPorousBaffle on 2 processors matches OpenFOAM v1912 and v2412.
- Layer addition and removal (`dynamicMotionSolverTopoFvMesh` with `layerAdditionRemoval`) now runs on decomposed cases. Each processor changes its own part of the layer. The decision uses the layer thickness over all processors (minimum, maximum and mean over the layer cells' edges, OpenFOAM's measure). A `displacementLayeredMotion` region with a `uniformFollow` side now moves with that patch's mean displacement over all processors, so a processor without faces of the patch moves too. `vela reconstructPar` reconstructs fields at a time whose processor meshes changed topology once `reconstructParMesh` has written the complete mesh there. (The v2412 sphereDrop tutorial with its Allrun-parallel.)
- Decomposed and cyclic runs with the `simple` LES test filter (dynamicKEqn, dynamicLagrangian) and with pressure-implicit porosity (porousSimpleFoam `SIMPLE/nUCorrectors`): the filter's face sums and `laplacian(trTU, p)` now read the neighbour cells across processor and cyclic faces, as OpenFOAM does. Both used to be refused on meshes with coupled patches.
- PDRFoam cases run decomposed: `vela decomposePar` splits a v2412 mesh written at the start time (PDRMesh's baffled mesh in `0/polyMesh`) into each processor's `0/polyMesh` as v2412 does, `vela reconstructPar` reads processor meshes from there, and `activePressureForceBaffleVelocity`/`activeBaffleVelocity` work in decomposed runs with OpenFOAM's processor rules (v2412: each processor's pressure difference averaged over its own initial cyclic area, then summed; v1912: divided by the wall's total area). `flamePropagationWithObstacles` on 2 ranks matches v2412 (5e-9), also with the baffle opening.
- `semiPermeableBaffleMassFraction` runs in decomposed cases when both sides of each baffle face are on the same processor (decomposePar's usual split); a baffle cut between processors is still refused. The v2412 membrane tutorial on 2 processors matches OpenFOAM's own 2-processor run.
- LES `delta smooth` now works across cyclic and processor patches, so decomposed LES cases that use it run instead of being refused (OpenFOAM's face-cell wave: every coupled face starts it). Matches OpenFOAM v1912 on 2 processors (pitzDaily) and v2412's nozzleFlow2D within OpenFOAM's own noise.
- OpenFOAM v1912 inter-region heat transfer (`constantHeatTransfer`, `variableHeatTransfer`, `tabulatedHeatTransfer`) and `interRegionExplicitPorositySource` in decomposed runs, as in the heatExchanger tutorial's Allrun-parallel. v1912's porous zone is each processor's list of face neighbours, so its decomposed porosity differs from its serial one (a cell at a processor boundary has fewer internal faces); VelaCFD follows the decomposed run.
- OpenFOAM v2412 `compressibleInterIsoFoam` and `interIsoFoam` (isoAlpha and gradAlpha reconstruction) now run on decomposed meshes. The gradAlpha point stencil reaches cells on other processors, the flux bounding is synced across processor faces as in v2412, and the lagged mixture viscosity is used in parallel too. The v2412 depthCharge2D/3D, notchedDiscInSolidBodyRotation and sphereInReversedVortexFlow tutorials match OpenFOAM v2412's own 2-processor runs. plicRDF on decomposed meshes is still refused.
- The `setFlow` function object accepts processor patches.
- `VELA_DEVICE_CHECK=1` (CPU builds on Linux) reports CPU code that uses GPU
  memory, and GPU code that uses CPU memory, with the source line, without
  needing a GPU. See docs/architecture.md.
- `fieldAverage` `restartOnOutput`, `periodicRestart`/`restartPeriod` (v1912, v2412 and OpenFOAM 13 period rules) and `restartTime`; OpenFOAM 13/14 read `base`, `window` and `windowName` for the whole object (approximate window, `<field>Mean_<windowName>`) and keep a phase group last (`alphaMean.water`).
- `surfaceFieldValue`: OpenFOAM 13 `areaNormalAverage`, `areaNormalIntegrate`, `CoV` and `UI`; v1912/v2412 `sumDirection` and `sumDirectionBalance`.
- `fieldAverage` continues the averages of an earlier run on a restart, as OpenFOAM does unless `restartOnRestart` or `restartOnOutput` is set: each field's `totalIter` and `totalTime` are written to `<time>/uniform/<name>Properties` (OpenFOAM 13) or `uniform/functionObjects/functionObjectProperties` (v1912, v2412) and read back with the stored means and prime2Means. Averaging used to start again at the start time of every run.
- `vela foamToEnsight` on OpenFOAM v2412 cases writes v2412's layout: one EnSight case per region (`-allRegions`, `-regions`, `-region`), `data/constant/geometry`, cellZone parts, data directories numbered by `uniform/time` index, and v2412's log.
- `vela foamToVTK -legacy` writes v2412's legacy VTK files (`VTK/<case>_<index>.vtk`, one file per patch, and the `.vtk.series` file), binary or with `-ascii`. v2412 cases also get its `-no-point-data` and `-patches`/`-excludePatches` log lines.
- OpenFOAM 13/14 `foamToVTK -parallel` writes what OpenFOAM's decomposed run writes: each processor's legacy files in `processor<N>/VTK` (processor patches left out, title `<case>/processor<N>`), point values joined across the processors as in the undecomposed case, and `processor<N>_<file>` links in the case's `VTK` directory (not with `-noLinks`). It was refused.
- v2412 `foamToVTK -parallel` (XML and `-legacy`) writes one file per time holding every processor's piece in turn, as OpenFOAM's decomposed run does, with the point values at the processors' shared points joined as in the undecomposed case. It was refused.
- ISAT chemistry tabulation (`tabulation { method ISAT; }`) of OpenFOAM 13
  cases now takes the same decision as OpenFOAM 13 in every cell (add, grow
  or retrieve), so DLR_A_LTS, SandiaD_LTS and the GRI counter-flow flames
  match it. It is VelaCFD's own implementation of Pope's 1997 paper.
  OpenFOAM 14 cases with ISAT, refused until now, run too.
- fvDOM radiation with `useExternalBeam` (the solar beam of solarBeamWithTrees) runs in decomposed cases; it matches OpenFOAM's decomposed run to 1e-9.
- interfaceHeight function object in decomposed runs (each processor samples its part of the line, heights reduced as OpenFOAM does): verificationAndValidation/multiphase/StefanProblem no longer stops on it. Gate interfaceHeightV2412 decomposed case.
- The `smooth` LES delta now works in decomposed runs: its face-cell wave
  crosses the processor patches as OpenFOAM's FaceCellWave does (v1912 and
  v2412 decomposed throttle runs agree to round-off). Gate
  `cavitating` case throttleLESPar.
- `vela mapFields -consistent` accepts `-sourceRegion` and `-targetRegion` in v1912, v2412, OpenFOAM 13 and OpenFOAM 14 cases, with each version's log.
- `vela mapFields -consistent -subtract` subtracts the mapped source from the target fields in v2412 cases, as v2412 does.
- `vela mapFields` without `-consistent` on v1912 cases: system/mapFieldsDict `patchMap` and `cuttingPatches` as OpenFOAM's meshToMesh0 (the icoFoam cavity tutorial's cavityClipped step now runs). The v1912 log is OpenFOAM's for both forms.
- `VELA_MEM_REPORT=1` prints at exit the peak of the solver's backend (GPU) allocations, split by owner: mesh geometry, matrix addressing, colourings, sweep caches, GAMG hierarchy, equations, solve work arrays and turbulence. On the GPU it also gives the device memory in use at that moment.
- Sampled triangulated surfaces (`sampledTriSurfaceMesh`, v2412's `meshedSurface`) in decomposed runs: each triangle on the processor with the nearest cell, as OpenFOAM; v2412's injectorPipe tutorial runs its own Allrun with VelaCFD alone.
- `vela moveDynamicMesh -overwrite` (v2412+): one step, the moved points written to `constant/polyMesh`; `solidBodyMotionDisplacement` under `displacementPointSmoothing`; `surfaceMeshExtract -featureAngle` with binary writeFormat (binary `pointMesh/boundary`, read back too). mesh/moveDynamicMesh/rotorDisk_inclined (v2606) runs with only Vela: mesh identical, fields within 1e-13.
- MRF zones in cases with a `cyclicAMI`, `cyclicACMI` or `cyclicPeriodicAMI` rotating interface, which were refused before. As in OpenFOAM v1912 and v2412, the AMI faces on the zone side act as rotating walls unless `nonRotatingPatches` lists the AMI patches. Validated against OpenFOAM v1912 with simpleFoam and pimpleFoam (mixerVesselAMI2D with its rotor frozen as an MRF zone), serially and on 2 processes.
- OpenFOAM 13/14 moving non-conformal couples with `correctMeshPhi yes` now run decomposed. Each processor corrects the mesh flux on its own cells, with the processor faces coupled as OpenFOAM's are: the sub-mesh, regions over all processors, the Laplace solve's interfaces and the correction waves across processors. Results match OpenFOAM 13 on 3 processors to round-off. This applies to OpenFOAM 14's simpleRushtonNCC, propeller, annularThermalMixer and VoF mixerVessel.
- Decomposed OpenFOAM 13/14 cases with non-conformal couples that were meshed in parallel (snappyHexMesh and createNonConformalCouples run with `-parallel`, so there is no complete mesh or processor addressing) now run: the processor meshes are merged in memory, as OpenFOAM's reconstructPar does, to stitch the couples. A field function that reads the mesh with the couples as cyclicAMI pairs (such as a `zonal` internal field) no longer tries to stitch it.
- OpenFOAM 13 clouds on moving meshes with non-conformal couples (for example mixerVesselHorizontal2DParticles): the couples are stitched again at every move, and parcels cross them as OpenFOAM 13 does, by a ray onto the partner patch and a locate in the partner face's cell. In decomposed runs a parcel whose ray hits a face of another processor is sent there, so these cases now run decomposed. Previously the couples ran as cyclicAMI pairs.
- OpenFOAM 13 `decomposePar -mesh <name>` (the engine Allruns' swap meshes
  in constant/meshes, beside the decomposed case; a mesh never stitched
  needs no fvMesh/polyFaces), Function1 tables with `units` written in SI,
  turbulentBL's default exponent, and the engine's [CAD] unit in
  decomposePar. XiFluid/engine2Valve2D's parallel Allrun now runs every
  utility with only Vela; its foamRun still refuses the mesh swap in a
  decomposed run.
- OpenFOAM 13 `subsetMesh -region` and, in decomposed cases, `subsetMesh
  -parallel` and `extrudeToRegionMesh -parallel` (each kept or extruded cell
  stays on its processor), and `reconstructPar` of a region's uniform files.
  The multiRegion/film/hotBoxes Allrun now runs on 12 processors with only
  Vela and matches OpenFOAM 13's decomposed run to 1e-11.
- OpenFOAM 13 moving meshes with the refiner (a rigidBodyMotion or
  solidBody mover with `topoChanger { type refiner; }`, as in the
  `floatingObject` tutorial) run decomposed: the refiner works on the whole
  mesh at its moved points and the mover's initial points and weights
  follow it. 2- and 4-processor runs of `floatingObject` match OpenFOAM
  13's serial run.
- OpenFOAM 13 non-conformal couples in decomposed runs, static or moving
  (incompressibleFluid): `vela decomposePar` writes OpenFOAM 13's
  `nonConformalProcessorCyclic` patches, every process stitches the whole
  mesh and keeps its part, the stitched faces between processes are coupled
  through a halo, and the face fields are mapped across each new stitch with
  the two sides exchanged between processes. A rotating couple on 2, 3, 4
  and 6 processors matches OpenFOAM 13's serial run to round-off.
  `vela reconstructPar` writes the moved points of a decomposed moving mesh.
  Gate `foundationNonConformal` gains a 2-processor and a 3-processor case.
- OpenFOAM 13 potential free surface tutorials (`isothermalFluid` with `waveSurfacePressure`, static and moving oscillating box) match OpenFOAM 13: no energy equation in isothermalFluid, foamRun's `deltaTFactor` time-step rule, OpenFOAM 13's `sine`/`square` Function1, surfaceFieldValue face zones from zone generators, and the moving-mesh correctPhi sequence; gate foundationPotentialFreeSurface.
- OpenFOAM 13's `rigidBodyState` function object for `rigidBodyMotion` meshes: one table per moving body with the body origin, orientation (XYZ Euler angles), velocity and angular velocity, in `angleUnits` / `angularVelocityUnits` (`[rad]`/`[deg]`, `[rad/s]`/`[deg/s]`). Matches OpenFOAM 13 to 1e-10 in the `foundationRigidBodyVoF` gate.
- OpenFOAM 13 `rigidBodyForces` function object, and OpenFOAM 13's
  `forces` output format in Foundation cases; gate foundationRigidBodyVoF
  (a floating box in incompressibleVoF against stored OpenFOAM 13 results).
- OpenFOAM 13 incompressibleVoF rotatingCube (a solidBody zone turning
  inside non-conformal couples, the refiner limited to a `cellZone`) in
  decomposed runs: every process stitches the refined whole mesh after each
  change, and the refiner's `cellZone` may be split between processes. On
  2, 3, 4 and 6 processors (every split direction) the coarse copy matches
  OpenFOAM 13's serial run to 2e-12 over 40 steps and 34 mesh changes. Gate
  `foundationRotatingCube` gains a 3-processor case.
- OpenFOAM 13 `solidBody` movers of one `cellZone` together with the `refiner` topology changer, also across moving non-conformal couples, and the refiner's `cellZone`: the incompressibleVoF/rotatingCube tutorial matches OpenFOAM 13 to 7e-12 over 40 steps of refinement and unrefinement; gate `foundationRotatingCube`.
- `vela snappyHexMesh` (OpenFOAM 13 cases) adds layers next to oriented internal faceZones as OpenFOAM 13 does: the side faces of a one-edge string join each zone whose faces on that patch edge don't cancel, with OpenFOAM 13's flip, instead of refusing. A faceZone with a `type` entry but no `flipMap` now counts as unoriented, as OpenFOAM 13 reads it.
- OpenFOAM 14 cases: the `atmosphericBoundaryLayerVelocity`, `atmosphericBoundaryLayerTurbulentKineticEnergy` and `atmosphericBoundaryLayerTurbulentEpsilon` patch conditions (inletOutlet towards the layer's log-law profile) and `nutAtmosphericBoundaryLayerWallFunction`, so turbineSiting runs; they match OpenFOAM 14 to round-off, serial and decomposed.
- `#calc` reads component accessors of vectors and tensors (`$<vector>{centre}.x()`), as OpenFOAM 14's floatingBeam tutorial writes them.
- OpenFOAM 14 `massSource` fvModels with a `phase` in compressibleVoF cases: injection of one phase into its continuity, the alpha, p_rgh and energy equations, and the mixture momentum and turbulence equations with the fields' `sources` values (the OF14 compressibleVoF damBreakInjection tutorial).
- OpenFOAM 14 `const` transport with a constant `kappa` instead of `Pr`.
- OpenFOAM 14 cases with the restructured Lagrangian library's `dynamicParcelCloud` fvModel (for example stackPlume) now run and match OpenFOAM 14: the cloud's momentum source stays in every PIMPLE iteration, as OpenFOAM 14 keeps it.
- OpenFOAM 14's `multiValveEnginePistonMotion` and `multiValveEngineValveMotion` solid-body motions: a solid region (a piston or valve of a conjugate heat transfer engine, such as `multiRegion/CHT/engine2Valve2D`) follows the piston or valve of its fluid region's `multiValveEngine` mover. The solid points match OpenFOAM 14 exactly, with the valves open or closed.
- OpenFOAM 13/14 `heatFlux` function object for multicomponent fluids (unity and non-unity Lewis number energy diffusion), and the `heatFlux`, `specieFlux` and `patchFlux` includeFunc configurations. OpenFOAM 14's `specieFlux` is written per face (kg/s), as OpenFOAM 14 does; OpenFOAM 13 cases keep the per-area form.
- OpenFOAM 14's `greyMeanReaction` absorption-emission model (OpenFOAM 13's greyMeanCombustion, renamed) is read, with its coefficients in a `greyMeanReactionCoeffs` or `greyMeanReaction` dictionary. OpenFOAM 14's smallPoolFire2D matches.
- OpenFOAM 14 movers named by their motion solver (`mover { type solidBody; solidBodyMotionFunction { type rotatingMotion; ... } }`, `type list;` with sub-dictionaries, multiMotion) are read as their OpenFOAM 13 form.
- OpenFOAM 14's multiValveEngine mover: its piston and valve distance waves end at the other object's points (kivaTest and engine2Valve2D points equal OpenFOAM 14's). The movingMesh solver module swaps meshes at a meshToMesh topology changer's times, as OpenFOAM's does.
- `vela createNonConformalCouples -parallel` for OpenFOAM 14 cases: the processor meshes keep their own faces and get OpenFOAM 14's couple, error and `nonConformalProcessorCyclic` patches and `polyFaces` (mixerVessel's 8 processor meshes are identical to OpenFOAM 14's).
- `vela createZones -parallel`: each processor mesh gets its own zones, as OpenFOAM 13/14 make them, for the zone generators that only look at local geometry; other generators are refused.
- OpenFOAM 13/14 `vela refineMesh -parallel` keeps every refined cell on its parent cell's processor, over all of its zones' refinements (DTCHull's Allrun now runs end to end with only Vela).
- OpenFOAM 13/14 `vela reconstructPar` rebuilds a missing complete mesh with its hexRef8 `cellLevel`, `pointLevel` and `level0Edge`, as OpenFOAM does.
- OpenFOAM 13/14 `vela renumberMesh` renumbers the mesh's cell, face and point sets as OpenFOAM does (renumberSets); `vela decomposePar` and `vela topoSet` write OpenFOAM 13/14 sets as labelHashSets in OpenFOAM's table order.
- OpenFOAM 14 `vela splitMeshRegions` writes OpenFOAM 14's log (region and interface tables, the steps for every region) and sets the interface patches' fields to `extrapolatedCalculated` with the cell values; `-parallel` now works on OpenFOAM 14 cases, which write no cellRegionAddressing.
- OpenFOAM 14 warnings from function objects and `vela foamPostProcess` start "--> FOAM Warning:" as OpenFOAM 14's do, and OpenFOAM 14's `foamPostProcess` log names the function objects it constructs.
- OpenFOAM 13/14 `phaseScalarTransport` function object for incompressibleVoF cases: a tracer in one phase carried by that phase's flux (`alphaPhi.<phase>`, the second phase's being `phi - alphaPhi.<phase1>`), with the viscosity, constant or no diffusivity, `residualAlpha`, and `alpha<Field>` written beside the tracer. `#includeFunc phaseScalarTransport(...)` uses a built-in copy of its configuration file (the OF14 damBreakTracer tutorial).
- OpenFOAM 14 `volumeSource` fvModels with a `phase` in incompressibleVoF cases: injection of one phase into the phase fraction, the p_rgh continuity, the turbulence equations and (times the phase density) the momentum equation (the OF14 incompressibleVoF damBreakInjection tutorial).
- OpenFOAM 14 potentialFoam tutorials (potentialFoam/pitzDaily and cylinder) now match OpenFOAM 14: `#includeFunc streamFunction` and `foamPostProcess -func streamFunction` work without OpenFOAM's configuration files, and coded function objects can look a patch up with `mesh().boundary().findIndex(name)`.
- OpenFOAM 14 `propellerDisk` fvModel: an actuator disk whose thrust and torque follow a Kt/Kq table at the corrected advance ratio, with the rotation-speed `adjustment` from patch forces (written and restarted from `propellerDisk:n`), for the OF14 DTCHullProp tutorial. fvOption fields such as `propellerDisk:force` are now written by the incompressible solvers.
- OpenFOAM 14 rigid-body meshes move as OpenFOAM 14's multiRigidBody point mover does: weights w/(1 - w)^0.62 averaged with an optional `exterior` body, `innerDistance` optional, no `pointDisplacement` field, and its point mapping on refinement. floatingBeam matches OpenFOAM 14 to 6e-9 (points 2e-15); floatingObject with refinement matches it to 2e-10 (OpenFOAM against itself with points moved 1e-13: 4e-4).
- The rigid-body state file of OpenFOAM 13 and 14 cases is written in their form (`N ( a b )` lists, `deltaT`, the case's writePrecision).
- OpenFOAM 14's `sixDoFRigidBodyMotion` point mover (`mover { type sixDoFRigidBodyMotion; ... }`, wingMotion2D_transient): no pointDisplacement is read or written, and each point takes OpenFOAM 14's weighted average of the body's motion and the still exterior's. wingMotion2D_transient matches OpenFOAM 14 to 3e-13 after two steps.
- OpenFOAM 14's `solidElectricalConduction` fvModel in solid regions: the electric potential `phi` is solved with a constant conductivity or one that is a `fieldFunction` of T, and the Joule heating `div(I*interpolate(phi))` goes into the solid's energy. The current `I`, `phi`, `sigma` (`writeSigma`) and the heating are written and available to function objects. OpenFOAM 14's multiRegion/CHT/hotWire tutorial now runs, and its first iterations match OpenFOAM 14 to 1e-8 with tight solvers.
- Steady fluid regions without `p_rgh` (the `fluid` module) in OpenFOAM 13/14 `foamMultiRun` cases.
- OpenFOAM 14 `solidDisplacement` regions in `foamMultiRun` (multiRegion/CHT/thermalBending): thermal stress from the region's temperature, OpenFOAM 14's repeated displacement solve (PIMPLE `nCorrectors` and `D` tolerance), properties without a `thermoType`, and the `h` layer of `coupledTemperature` (`displacementGapHeatTransferCoefficient`, `wallLayersHeatTransferCoefficient`).
- OpenFOAM 14 wave start fields: an `internalField` of type `waveAlpha` or
  `waveVelocity` is the wave phase fraction or velocity at the field's time
  (as OpenFOAM 13's setWaves), and `waveAlpha`/`waveVelocity` patches without
  a `value` start from their cells, as OpenFOAM 14. OpenFOAM 14's
  floatingObjectWaves now runs.
- OpenFOAM 14 XiFluid runs stratified gases: `uInhomogeneous` (fu.u) and
  `bInhomogeneous` (ft.b) mixtures, their species equations, the cell-by-cell
  heat of formation and the flame speed's equivalence ratio. The stratified
  tutorial matches OpenFOAM 14 (to round-off with linear schemes). The gas
  energies and densities (`h.u`, `h.b`, `rho.u`, `rho.b`) can be written with
  `writeObjects`.
- Zone-mixture solids (OpenFOAM 14 `zonalMixture`, v2606 `pureZoneMixture`) now run decomposed. On a split that puts a zone boundary on a processor boundary, Vela gives the serial result; OpenFOAM 14's own decomposed run differs from its serial run there.
- OpenFOAM 14 solids with `mixture zonalMixture`: each listed cellZone gets its own properties, as in OpenFOAM 14 (zones must not overlap and must cover the mesh). This unblocks the zonal solid in the OpenFOAM 14 reverseBurner tutorial.
- The OpenFOAM run environment's RunFunctions has `remove0DirFields` (used by OpenFOAM v2606 tutorials such as snappyMultiRegionHeaterImplicit).
- The OpenFOAM run environment has `wmake` and `wclean` commands that say VelaCFD cannot build OpenFOAM source code and fail, in place of "command not found" (tutorials such as planarPoiseuille build a validation program).
- An OpenFOAM run environment, so that OpenFOAM tutorial scripts (`Allrun`, `Allclean`) run unchanged with VelaCFD and no OpenFOAM installation: `source <prefix>/share/velacfd/openfoam-env/etc/bashrc` puts on `PATH` one command per OpenFOAM application and utility VelaCFD runs (made from the new `vela -listCommands`) and VelaCFD's own `RunFunctions`, `CleanFunctions`, `foamRunTutorials`, `foamCleanTutorials`, `foamCleanCase`, `foamCleanPolyMesh`, `foamLog`, `foamSequenceVTKFiles` and `paraFoam`, for both OpenFOAM lines. See docs/openfoam-env.md.
- `vela foamMergeCase` and `vela foamUnMergeCase`, for OpenFOAM Foundation tutorials built from another case and the differences in their `.orig` files (the merged files of all 11 OpenFOAM 13 tutorials that use them match OpenFOAM 13's).
- `createBaffles`, `splitBaffles` and `splitMeshRegions` accept `-parallel`: the serial utility runs on the merged processor meshes and each mesh it writes is decomposed again with every cell on its processor, so OpenFOAM 13's shellAndTubeHeatExchanger Allmesh runs with only VelaCFD.
- `vela polyHexcoreMesh` refines like snappyHexMesh's `resolveFeatureAngle` between neighbouring cells too (`refinement { curvatureNeighbours true; }`, set when it reads a snappyHexMeshDict): two neighbouring cubes whose surface normals differ by more than the angle both go to the surface's finest level, so gently curved surfaces such as propeller blades get the same refinement as with snappyHexMesh.
- `vela polyHexcoreMesh` builds multi-region meshes: several `locationsInMesh` give one cell zone per location and one face zone per pair of regions (`<first>_to_<second>`), as snappyHexMesh makes them for `splitMeshRegions -cellZones`. snappyMultiRegionHeater (v1912, v2412 and its Implicit variant) and sphere_multiRegion now mesh straight from their snappyHexMeshDict; two locations in one region are refused. Gate `multiRegion`.
- fireFoam's pyrolysis region (`reactingOneDim` and `thermo` panels) in decomposed runs: conduction across the region's processor faces, the mapped walls coupled to the gas across processors, and global pyrolysis log lines and solid time-step limit. fireFoam's compartmentFire tutorial now runs its whole Allrun (8 processes) with only Vela. Moving panels (`moveMesh true`), `qrHSource` and film-covered panels are refused in decomposed runs.
- `vela reconstructPar` reconstructs v2412/v2606 Lagrangian clouds at times where the processor meshes have moved (it refused them before; `uncoupledKinematicParcelDyMFoam` `rotor2DAMI` decomposed). The reconstructed points are written at `writePrecision` and the moved mesh's `meshPhi` is written as v2412 does.
- `redistributePar -overwrite` redistributes a decomposed case that has a finite-area mesh to another processor count (v2412 and later; the area mesh and fields follow the new processor meshes, an approximation of faMeshDistributor that gives v2412's files with method simple), collated cases included. filmPanel0's whole Allrun-parallel now runs with only Vela and gives v2606's film fields.
- v2606 `dynamicContactAngle` keeps the contact angle as the field `dynamicContactAngle:theta` (written with the film; without `Utheta` or `Ttheta` each step adds a sample to the last angle).
- `redistributePar` prints its notices (the scotch split and the area mesh approximations were recorded but never shown).
- `vela redistributePar -overwrite` (the meshes replace the processor meshes in `constant`; processors past a smaller count keep empty meshes and fields) and `-region` (v1912 and v2412), as the v2412 snappyMultiRegionHeater tutorial runs them.
- Decomposed runs accept more processor directories than ranks when `system/decomposeParDict` asks for as many processors as there are ranks, as OpenFOAM does.
- `vela changeDictionary -parallel` changes each processor's files.
- Utilities run with `-parallel` on the merged mesh (splitMeshRegions, createBaffles, ...) keep restore0Dir -processor copies of `0.orig` and decompose the fields they write from them (splitMeshRegions' region fields); linked files in `constant` stay links.
- `vela refineMesh` refines wedge meshes with a refineMeshDict (the
  multiDirRefinement cell cutter treats wedge patches as ordinary boundary
  patches), as the v2412 nozzleFlow2D tutorial does. Without a dictionary,
  or with hexRef8 refinement, wedge meshes are still refused. Gate
  `refineMesh2412` step wedge.
- `relativeVelocity` `rotationMode solidBodyRotation` (OpenFOAM v2606): the
  solidBody `rotatingMotion` of `constant/dynamicMeshDict`, Omega = omega(t)
  times the axis as written, in the cells of its cellZone (the propeller
  tutorial).
- Flow-driven rigid-body and sixDoF mesh motion now run decomposed when the
  mesh has symmetry planes (OpenFOAM 13 `DTCHullMoving`): the plane normals,
  the patch edges and the point constraints are those of the whole patch, so
  a 2-processor run matches OpenFOAM 13's serial run.
- `prghTotalPressure` accepts the `psi none; gamma ...;` entries that
  OpenFOAM 13's `decomposePar` and `foamFormatConvert` write.
- `vela decomposePar` (and the other field-writing utilities) now evaluate a `rotatingWallVelocity` patch that has no `value` entry, as OpenFOAM's constructor does, instead of refusing it (the v2412 `mixerVesselAMI` tutorial's shaft).
- The setFlow function object's rotation and vortex modes run decomposed: processor patches take the neighbour cells' velocity and their faces get the flux from the raw face centres, as OpenFOAM (sphereInReversedVortexFlow's own Allrun). Gate `interIso` case sphereInReversedVortexFlowPar.
- `sets` `setFormat csv` (v1912 per field type, v2412 one buffered file, OpenFOAM 13 one file per set with `U_x` names) and OpenFOAM 13 `points` sets (`ordered yes` tracked from point to point with distances, `ordered no` every point found in a cell).
- The `sets` function object samples symmetric-tensor fields (`turbulenceProperties:R` read by `postProcess` or published by `turbulenceFields`), with OpenFOAM's point constraints of symmetry, symmetryPlane and wedge patches applied to the tensors in cellPoint interpolation. v2412 cases log the sets as v2412 does ("Sampled set:" with each set's writer).
- Interpolation schemes `limitedCubic`, `limitedCubicV`, `limitedCubic01`, `filteredLinear2` and `filteredLinear2V` (OpenFOAM's limiters, scalar, |U|^2 and V forms).
- `Gauss harmonic` laplacian schemes: a cell-field diffusivity is interpolated as the reciprocal of the reverse-linear interpolate of its reciprocal, as OpenFOAM does (tensor diffusivities are refused, as in OpenFOAM).
- Gradient schemes `Gauss skewCorrected linear`, `pointCellsLeastSquares` (least squares over the cells and boundary faces that share a point), `fourth` (leastSquares plus OpenFOAM's fourth-order correction), and `cellLimited<cubic> rt` / `cellLimited<Venkatakrishnan>` / `cellLimited<minmod>` limiter functions (the cubic coefficients of each OpenFOAM release: v1912, v2412 on, OpenFOAM 13/14). pointCellsLeastSquares and fourth refuse coupled, processor, moving and wedge meshes for now.
- `vela snappyHexMesh` on v2412-or-later cases: `faceZoneNaming region` on zoned refinement surfaces (a faceZone per surface region, named after its patch, with that region's master/slave patches), and v2606's log forms (warning line numbers, displacement scaling line). Gate snappyHexMesh2412 case fzn.
- `vela snappyHexMesh`: `useTopologicalSnapDetection false` on v2412 and later cases (the geometric problem-cell test: a trial snap, then baffles on the faces of the cells it squashes). The faceZoneRegions tutorial now meshes as v2606 does.
- `snappyHexMesh -parallel` refines along explicit feature edges (`features` in `castellatedMeshControls`) on each processor too: the feature particles cross the processor faces as OpenFOAM's do, and log and processor meshes match OpenFOAM v2412. Explicit feature snapping (feature attractors, baffle edges, reverse attraction and stringing over the processors) runs per rank too.
- `snappyHexMesh -parallel` meshes each processor's own part for gap refinement too (`gapLevel` in refinement surfaces and regions): gap rays across processor faces start from the lower rank's cell, the gap-size walk crosses processors, a processor may be left without cells by a rebalance, and the refined patch faces, straight-edge points and non-manifold points are merged and duplicated across the processors. OpenFOAM v2606's `mesh/snappyHexMesh/gap_detection` gives OpenFOAM's log and processor meshes. Gap blocking (`blockLevel`, v2412 and v2606) is per processor as well: the walk from the blocked surfaces crosses the processors and the blocked cells are removed across the processor cuts (a decomposed `opposite_walls` gives OpenFOAM's log and processor meshes). Gap blocking with v1912's walk still uses the serial mesher decomposed again.
- `snappyHexMesh -parallel` adds layers on each processor's own part as well: layer counts, thicknesses, the medial-axis mover and the layer truncation are synced across the processor faces, the extrusion keeps the processor patches, and the mesh is balanced again at the end, as OpenFOAM does. Log and processor meshes match OpenFOAM v2412. The `layerSets` and `layerFields` output is written per processor too. Layers with faceZones still use the serial mesher decomposed again; layers that need the initial balancing (`maxLocalCells` reached) or new inter-processor patches are refused.
- `snappyHexMesh -parallel` now meshes `locationsOutsideMesh` cases on each processor (OpenFOAM v2412 and newer, hierarchical and simple decomposition). The leak path is walked across the processors, and `useLeakClosure` hole closure finds and closes the hole the same way OpenFOAM does. The processor meshes, the log, the leak path and `unnamedClosureFaces.vtp` match OpenFOAM v2412 and v2606 on the `sphere_gapClosure` and `motorBike_leakDetection` tutorials, including the deliberately failing first run of `motorBike_leakDetection`.
- `snappyHexMesh -parallel` now meshes each processor's own part, as OpenFOAM does, when the case only castellates (`snap` and `addLayers` off, no zones) and decomposes with `hierarchical` or `simple`: refinement runs across processor faces, the mesh is rebalanced during refinement (`maxLoadUnbalance`, `maxLocalCells`) and at the end ("Doing final balancing") with OpenFOAM's redistribution order, and each rank holds only its own part. The processor meshes and the log match OpenFOAM v2412. Other parallel cases still use the serial mesher decomposed again, with its notice.
- `snappyHexMesh -parallel` with scotch decomposition (OpenFOAM v2412 and newer) now meshes on each processor too, balancing as OpenFOAM's scotch does in parallel: the whole cell graph goes to the master, Scotch splits it there and each processor gets its part back. The processor meshes and log match OpenFOAM v2412 and v2606 on the `lumpedPointMotion/building` tutorial and on castellated, snapped and layered gate cases. ptscotch is balanced the same way, with a notice that OpenFOAM's PT-Scotch splits the cells differently. Cases with directional refinement or the `displacementMotionSolver` layer shrinker still use the serial route, because those steps don't run per processor yet.
- `snappyHexMesh -parallel` on each processor now snaps meshes whose symmetry-plane points lie on processor boundaries: the plane normal is summed over all processors and the corner constraints are combined across processor copies, as OpenFOAM's `pointConstraints` does. This used to be refused. When balancing leaves two copies of a hanging point, where processors met only along an edge, the copies are merged with a notice so refinement can go on; OpenFOAM keeps them apart. Approximations made in a per-processor run are now listed at the end of the run.
- `snappyHexMesh -parallel` snaps each processor's own part too: patch displacement, smoothing and scaling back run across processor faces, zone baffles are made, split and merged over the processors, and implicit feature snapping gathers each point's face normals from every processor, as OpenFOAM does. Log and processor meshes match OpenFOAM v2412. Cases with `nSmoothInternal` or `nFaceSplitInterval` still use the serial mesher decomposed again, with its notice.
- `snappyHexMesh -parallel` meshes each processor's own part for surfaces with `faceZone` and `cellZone` too: cell zones walk across processor faces, faces between cell zones get their zones from both sides, free-standing zone faces are split into regions and oriented across the processors, and the final balancing keeps the cells on both sides of a zoned face together, as OpenFOAM does. Log and processor meshes match OpenFOAM v2412. `faceZoneNaming`, `faceZoneControls` and `locationsInMesh` cases still use the serial mesher decomposed again.
- OpenFOAM v2412 topological cuttingPlanes and isoSurfaces in decomposed runs
  whatever the processor faces: their tet base points are found as v2412 does
  (the lower processor with both cells' centres, reindexed on the other side)
  instead of being refused when a face's first vertex does not serve, and
  isoSurfaces (topo) are cut on each processor. The propeller tutorial's
  decomposed surfaces now run. Point values of the cuts follow v2412's
  cellPointWeight tet search (tet base points, nearest tet outside the cell):
  the propeller's serial cut values are identical to OpenFOAM v2606's.
  Decomposed volPointInterpolation next to cyclicAMI patches normalises with
  the largest copy of a shared point's interpolated one, as v2412.
- v2412 surfaces in decomposed runs: the processors' surfaces merged as v2412's surface writers merge them (boundary points within 1e-10 of the mesh size, lowest point kept, point values of the last copy), so v2412 topological cuttingPlanes with `interpolate true` run decomposed (cellPoint across processor boundaries); ascii vtk surfaces on v2412 cases with v2412's 9 values per line. Gate v2412TopoCutParallel (interpolated raw and vtk cuts).
- `vela topoSet`: `searchableSurfaceToCell` with `triSurfaceMesh` or `closedTriSurfaceMesh` (a closed STL/OBJ surface in constant/triSurface), as OpenFOAM v2412/v2606 select the enclosed cells; heatTransfer/solidFoam/multiSolidWithAnisoConduction (v2606) gets the same zones as v2606.
- `transformPoints -parallel` for v2412 and OpenFOAM 13/14 cases: each processor's points (and, with `-rotateFields`, fields) are transformed as OpenFOAM's decomposed run does, processor patches writing the cells next to them (`-recentre` and `-auto-centre` are refused in parallel).
- `turbulentInlet` runs in decomposed cases. Each processor draws for its own faces, as OpenFOAM does, and OpenFOAM 13/14 cases take the Foundation versions' per-processor seed, so a decomposed run matches OpenFOAM's decomposed run (OpenFOAM 14 rivuletPanel on 4 processors: 1e-14).
- `decomposePar` `multiLevel` decomposition (simple and hierarchical levels) for v2412 and OpenFOAM 13 cases, with each version's log.
- v2412 `decomposePar -fields`.
- `blockMesh -blockTopology` (v2412 and OpenFOAM 13) and v2412 `-write-obj`, writing `blockTopology.obj` and `blockCentres.obj`; v2412's old-name warnings for `-blockTopology` and `convertToMeters`.
- `vela topoSet` accepts `-time <t>` and `-latestTime`, and `vela checkMesh` accepts `-noTopology`, in v2412, OpenFOAM 13 and OpenFOAM 14 cases, with the same sets and logs as OpenFOAM.
- `vela blockMesh` accepts `-noClean`/`-no-clean` in v2412 cases, and otherwise deletes the old `polyMesh` directory first, as v2412 does (stale files such as `cellLevel` no longer survive a rerun).
- `vela faceAgglomerate -parallel` and `vela viewFactorsGen -parallel` for OpenFOAM v1912 cases, matching v1912's own parallel runs byte for byte (lockstep agglomeration across processors, rays traced through v1912's distributed wall surface, its mapDistribute order). The serial v1912 files (finalAgglom, F, globalFaceFaces, visibleFaceFaces, mapDist) are now also written in OpenFOAM's exact list layout.
- The v2412 `actuationDiskSource` runs decomposed: the reference velocity, density and cell count (and the variableScaling disk sums) are summed over processors, the monitor-point warning is printed only when no processor holds the point, and only the master writes the file, as v2412 does. Gate v2412Atmospheric case kEpsilonPar.
- OpenFOAM v2412's `binField` function object with the `singleDirectionUniformBin` model (patch and cellZone sums per bin, `decomposePatchValues`, `cumulative`, given or geometric limits), as used by the v2412 simpleCar and motorBike tutorials. Other bin models are refused.
- OpenFOAM v2412 cases: `forces` and `forceCoeffs` name their fields `force`, `moment`, `forceCoeff` and `momentCoeff` without the `<name>:` prefix unless `useNamePrefix` is set, as v2412 does; `forceCoeffs` also makes its coefficient fields available to later function objects.
- `surfaces` with `surfaceFormat boundaryData` write lists of equal values in OpenFOAM's compact `N{value}` form, and in OpenFOAM v2412 cases each file with v2412's FoamFile header and closing line.
- `vela blockMesh` builds cyclicACMI couples defined in a v2412
  blockMeshDict, each blockage on the same block faces as its couple, as
  OpenFOAM v2412 does: the duplicate-face warnings, the AMI and coverage log
  of the block topology and of the mesh, and the written `scale` table.
  cyclicPeriodicAMI patches get their v2412 written form (periodicPatch,
  no required match, nTransforms/nSectors/maxIter off their defaults).
  v2412's oscillatingInletACMI2D, oscillatingInletPeriodicAMI2D and
  TJunctionSwitching meshes are identical to v2412's.
- v2412 cases: sets and probes with `interpolationScheme cellPointFace` (serial runs), `volFieldValue` with `operation none`, and `momentum` with `useNamePrefix`. Gate `cavityFOsV2412` compares the pisoFoam/RAS/cavity function objects with stored v2412 output.
- `vela checkMesh` takes `-region`, `-regions` and `-allRegions` as OpenFOAM
  v2412 does, and with `-allGeometry` logs and writes the AMI weight sums of
  mapped patches sampled with `nearestPatchFaceAMI`
  (`postProcessing/<region>/checkMesh/*.vtp`). `vela blockMesh` writes such
  patches with the AMI entries v2412 adds (`AMIMethod`, `requireMatch`,
  `restartUncoveredSourceFace`, ...).
- Decomposed compressibleInterIsoFoam runs (OpenFOAM v2412, depthCharge3D): the isoAdvector stencil reaches across processor patches, as in interIsoFoam; results match v2412's own decomposed run. The phase-fraction log line now prints `Max(alpha) - 1` as v2412's compressibleInterIsoFoam does.
- `vela decomposePar` takes OpenFOAM v2412's method `structured` (the layer
  of cells next to the given patches split by an inner simple/hierarchical
  method, then carried through the mesh) and `-fields` (fields over the
  existing processor meshes), prints geomDecomp's 1/2D-direction warnings,
  and writes `mappedField` patch fields in v2412's form. The v2412 fireFoam
  panel tutorials' decomposition steps now run with only Vela.
- Decomposed runs now support the v2412 cloud function objects that were refused on more than one processor: `particleZoneInfo` (records of a parcel from every processor are combined on the master, as v2412 does, including on restart), `cloudInfo` with a `selection`, `dataCloud` and `vtkCloud` with a selection. Output matches OpenFOAM v2412 on 2 processors.
- Decomposed runs with `cellPointFace` sets fall back to `cellPoint` with a notice instead of refusing, and sets that are switched off are no longer built.
- Decomposed v2412 surface films: a film with more than one film-coupled patch (hotBoxes), film injection into clouds, clouds landing on a region film or on a velocityFilmShell wall (pitzDailyWithSprinklers, liquidFilmStepWithSprinklers), finite-area filmSeparation, and the filmFlux function object now run with `-parallel` and match OpenFOAM v2412's own decomposed runs (1e-9 or better). Gate v2412HotBoxesFilm, and a 2-processor stage in filmV2412.
- `recycleInteraction` runs decomposed: each processor draws its recycled parcels' inlet area fractions from its own random stream and sends them to the processor that owns that part of the inlet patch, as OpenFOAM v2412 does. Parcels that reach a recycle patch while moving between processors are no longer lost. Matches v2412's 2-processor run.
- OpenFOAM v2412's `turbulentDigitalFilterInlet` on scalar fields (for example a temperature carried by `scalarTransport`): one time and two plane integral scales, `R` as the variance and the mean added without the flow-rate correction, as v2412 does. The fluctuations match v2412's for the same seed.
- OpenFOAM v2412 `distributedDIC` and `distributedDILU` preconditioners are accepted and run as DIC/DILU (factorised within each processor, so decomposed runs take other iteration counts than v2412, with a notice); the solver log keeps v2412's names (`distributedDICPCG`). The `parProfiling` wrapper solver runs its `baseSolver`, and the `parProfiling` function object is accepted without an MPI timing report. The v2412 tutorial IO/cavity_parProfiling now runs its whole Allrun with only VelaCFD.
- OpenFOAM v2412 `DMD` in decomposed runs (cylinder2D): v2412's tree sums and parallel TSQR (`nAgglomerationProcs`), per-processor snapshot0 and mode fields; `mapFields` keeps its mapped region in decomposed runs too, so `DMD` with `region` runs there. `DMD` also takes `fieldAverage`'s `Prime2Mean` symmTensor fields and `yPlus`. Results identical to v2412's decomposed run.
- `createROMfields` (OpenFOAM v2412): fields rebuilt from DMD modes at chosen times, serial or `-parallel`.
- Solvers' `-postProcess` accepts `-field`/`-fields`, as OpenFOAM's solvers.
- DPMFoam and MPPICFoam cases on meshes with a turning cyclicAMI now run in OpenFOAM v2412 cases and match v2412: the parcel's crossing of the AMI (a ray over the faces the weights name, the patch `fraction` left untracked), the AMI's share of the cell-point interpolation, the moving-tet cubic solved as v2412 does, the mesh's cell centres for moving tets, no ddtCorr on AMI faces, and the carrier's old phase fraction taken when `correctPhi` is on. OpenFOAM v1912 cases with coupled patches stay refused, since v1912 loses parcels at a turning AMI.
- Decomposed `dsmcInitialise` and `dsmcFoam` runs (`-parallel`), as OpenFOAM v1912 and v2412 run them: each processor's random generator is seeded with its number, molecules cross processor faces to the neighbour and move on, the fields' processor patches take the neighbour's cells, the log sums the processors, and every processor writes all processors' particle counts. The v2412 supersonicCorner and wedge15Ma5 tutorials now run from their own Allrun.
- v2412 cases: Lagrangian cloud files of the DSMC and molecular dynamics clouds are written in v2412's layout (`arch` header entry, v2412's blank lines).
- The `energySpectrum` function object runs in decomposed cases as OpenFOAM
  v2412 does (every processor's cells scattered to their IJK slots on the
  master, the extents global), and logs v2412's "Mesh extents" and
  "Number of cells" lines. v2412's decayIsoTurb Allrun runs with only Vela.
- `extractEulerianParticles` in decomposed OpenFOAM v2412 runs: regions joined across processors, particles reduced as v2412 does and held by the master, nLocations split per processor; every processor's cloud and properties files match v2412's (eulerianInjection). v2412 also reads patch values on patch 0 (v1912 gives zero there). Gate `v2412ExtractEulerianParallel`.
- In v2412 cases, finite-area Laplacians apply the non-orthogonal correction on any mesh and keep the skew correction vectors however small, as v2412 does, and the plate of `vibrationShell` accepts the `leastSquares` gradient for its corrected Laplacian.
- v2412 `setFields` on area fields (with `clipPlaneToFace`/`clipPlaneToCell` sources) and areaWrite output under the area mesh name `region0`: the planeTransport, sphereTransport and liquidFilmFoam cylinder tutorials now run their whole Allrun.
- OpenFOAM v2412 floatingObject: `accelerationRelaxation` as a Function1
  of time (rigidBodyMotion), Crank-Nicolson `ddt0` advanced once per time
  step, and v2412's plain high-order alpha flux in the VoF solvers that
  share `alphaEqn.H`. Gate `floatingObjectV2412`.
- OpenFOAM v2412 icoReactingMultiphaseInterFoam interface mass-transfer models: `interfaceOxideRate` with the `timeVaryingMassSorption` boundary condition, `kineticGasEvaporation` and `diffusionGasEvaporation` (Antoine saturation pressure), `includeVolChange`, and the multi-component phase's `addDiffusion`; the oxideFormation and poolEvaporationMultiComponent tutorials match v2412, gate `icoPhaseChangeV2412`.
- OpenFOAM v2412 `interfaceHeatResistance` phase-change model for `interCondensatingEvaporatingFoam` (StefanProblem tutorials): cut-cell interface area, interface-resistance latent heat and the spread pressure source.
- Surfaces function object: v2412's `type interface` surface (geometricVoF
  sampledInterface) for interIsoFoam and compressibleInterIsoFoam, with
  v2412's extra interface reconstruction at write times, the `vtp` surface
  format (v2412's alias of `vtk`), and v2412's raw-file headers. Gate
  interfaceSurface2412.
- interIsoFoam in the OpenFOAM v2412 dialect (`reconstructionScheme` plicRDF, gradAlpha, isoAlpha) runs on decomposed meshes: the zoneCPC stencil reaches the cells and boundary faces of other processors that share a point, cells next to the interface are marked across processors, the plicRDF residuals are global, and the flux bounding passes its corrections across processor faces, as v2412 does. Cyclic patches together with decomposition are refused. The discInConstantPorousFlow tutorial's decomposed steps run.
- The v2412 `kineticGasEvaporation` mass-transfer model of icoReactingMultiphaseInterFoam runs decomposed. Decomposed v2412 point interpolation now adds the cyclicAMI contributions across processors (each processor's own faces, the other side's face values gathered), keeps the lowest processor's copy of a shared point, and matches shared points through the processor faces, so the two coincident sides of an AMI stay apart. Gate icoReactingV2412 case mixerPar.
- OpenFOAM v2412 `log` and `pow` function objects, and v2412 `solverInfo`
  residual fields in pimpleFoam/pisoFoam cases (smoothSolver, PCG and PBiCG
  solves, one field per solved vector component).
- The built-in etc settings also cover `caseDicts/foamyHexMeshDict`, for foamyHexMesh cases read without an OpenFOAM installation.
- `vela noise` follows OpenFOAM v2412 in v2412 cases: its log form, `surfaceNoise` reading the EnSight case up to the window check, and `-parallel`, so the vortexShed tutorial's noise steps stop as v2412's do.
- `vela PDRsetFields` on v2412 cases writes v2412's forms: `U` (v1912: `Ubet`), the kinematic `nut` (v1912: `mut`), the ground patch `ground` and the `patchNames { ground ..; outer ..; }` overrides, panel `minThresholdValue` and PDRMeshDict's `wallPatch`/`cyclicMasterPatch` entries, v2412's zero-thickness rule for blow-off panels and its classification log. An outer region around the PDRblock (PDRblockMesh `outer`) is accepted: its cells get the default values, as in v2412. The v2412 tutorial preProcessing/PDRsetFields/simplePipeCage now runs its whole Allrun with only Vela, with every written file identical to v2412's; gate PDRsetFields2412.
- `vela reconstructPar` on v2412 cases reconstructs clouds with collision records (compact field fields) and takes `-lagrangianFields`, and writes DimensionedFields in v2412's layout: the hopper tutorial's reconstruction is now identical to v2412's.
- It also reconstructs binary clouds, several clouds at a time and clouds without particles (such as the referredParticleCloud of a parallel collision run), with every file and the log identical to v2412's on the IO/fileHandler tutorial. Binary cloud files written in v2412 cases use v2412's layout.
- `vela decomposePar` on v2412 cases decomposes clouds with collision records, binary clouds, several clouds and the DimensionedFields that clouds leave (which it skipped before), and `-lagrangianFields` lists that span lines in a quoted shell argument are read as v2412 reads them.
- `vela redistributePar -decompose` on v2412 cases writes what v2412 writes: method scotch is split as v2412 does (it was refused), the processor files are decomposePar's v2412 forms, and procAddressing has v2412's layout. Collated output uses v2412's collated form, and existing processor directories, collated ones included, are removed first. Redistributing a decomposed v2412 case with scotch notes that the new split is serial scotch's, not v2412's PT-Scotch split.
- `vela renumberMesh` on v2412 cases takes `-renumber-method random` (v2412's Fisher-Yates shuffle) and names the method in its log. The mesh/parallel/cavity tutorial now runs from its own Allrun with Vela only.
- `vela decomposePar -fileHandler collated -force` on v2412 cases removes existing processor directories instead of refusing, and collated cases whose time `uniform/` directories hold plain files are read.
- OpenFOAM v2412 `dynamicRefineFvMesh` with a `solvers` motion list in decomposed runs (`-parallel`): each processor refines what the whole mesh selects, `points0` is mapped with the whole mesh's bounding boxes, then the mesh moves. `reconstructPar` on a v2412 case reconstructs times whose processor meshes changed topology (after `reconstructParMesh`), with the processors' hexRef8 data combined as v2412 does. The oscillatingBox tutorial's Allrun runs with only Vela. Gate v2412RefineMotionParallel.
- OpenFOAM v2412's `relaxed` snGrad scheme (`Gauss linear limited relaxed 0.33`, as in the v2412 nonOrthogonalChannel tutorial) for the incompressible solvers, with the field relaxation factor `snGrad(<field>)`. A quoted (regex) keyword is now also found by its exact text, as in OpenFOAM, so `"snGrad(p)" 0.5;` applies to `snGrad(p)`.
- Decomposed rigidBodyMotion runs with symmetryPlane patches in pointDisplacement (OpenFOAM v2412's DTCHullMoving): the symmetry normal is averaged over all processors, shared-point constraints are combined over their copies, the displacement of shared points is synchronised before the corner constraints, and the motion weights come from OpenFOAM's point-edge distance wave carried across processor patches. V0 is written without the processor halo. Gate `v2412RigidBodyParallel`.
- `vela setExprFields` and `vela setExprBoundaryFields` follow OpenFOAM v2412 on v2412 cases: `readFields` preloads fields, `fieldMask` and `dimensions` (unit names), the v2412 log, only cells set by an unmasked expression, no dimension checks, fields read from the time's files, and binary output in the case's writeFormat. Cases with `libs` in controlDict are refused only when an existing field is modified. Gate setExprFields2412.
- OpenFOAM v2412 `sets` output and results: one buffered raw file per set
  (`<set>_<scalars>_<vectors>.xy`), and `average`/`min`/`max`/`size`
  results per set and over all sets for `valueAverage` and the like.
- `multiply` of vectors and tensors (scalar times vector or tensor, outer
  product of two vectors) with v2412's log lines, and `grad` of the flux
  `phi` (or another surfaceScalarField), as OpenFOAM v2412.
- `vela snappyHexMesh` on v2412 cases adds layers in `addLayersControls nOuterIter` passes, as v2412 does: each pass adds its slice of every point's layers on the patch the last pass left, the layer counts and thicknesses carry over between passes, and the faceZone points are merged back once at the end. The side faces that layers add on a faceZone now take v2412's zone flip (from the mesh edge's direction). The v2412 tutorial mesh/snappyHexMesh/addLayersToFaceZone (nOuterIter 3) now gives v2412's mesh and log exactly; gate snappyLayersOuter2412.
- OpenFOAM v2412 `streamLine` output: repeated positions dropped and
  `setFormat vtk` written as v2412's single `track0.vtp`.
- `vela surfaceMeshExtract` writes OpenFOAM v2412's VTK PolyData surface
  (`.vtp`, binary, the zones as "region" cell data) and takes `-constant`
  (constant/ first in the selected times). v2412's ellipsekkLOmega Allrun
  runs with only Vela.
- v2412 topological `cuttingPlane` surfaces in decomposed runs: each processor cuts its own cells, face for face as v2412 (vortexShed's zNormal plane).
- v2412 topological `cuttingPlane`/`isoSurface` sampled surfaces now run on meshes with cyclic and cyclicAMI patches (propeller, rotatingFanInRoom), and v2412 cell-to-point interpolation divides boundary point values by the interpolated one when the mesh has separated coupled patches, as v2412's volPointInterpolation does (point values on non-conformal cyclicAMI patches were a few percent off).
- OpenFOAM v2412 `turbulentDigitalFilterInlet` (vector and scalar, `nearestFaceAMI` too) and `turbulentDFSEMInlet` in decomposed runs, matching v2412's parallel results, and decomposePar/redistributePar writing both in v2412's form. `columnAverage` on symmTensor fields (`UPrime2Mean`) and v2412's `columnAverage(<field>)` result name. The oneCellThickPlaneChannel tutorial now runs its whole Allrun with only Vela.
- OpenFOAM v2606 films with immersed moving bodies (`kinematicThinFilmIBM`, the windshield tutorial) run decomposed, as v2606 does: stencil radius and donor search over every processor, donors in v2606's order. Windshield on 2 processors matches v2606's own 2-processor run to 1e-11; gate `filmIbmV2606` gains a 2-processor stage.
- OpenFOAM v2606 thermal shells on named area meshes (the `.multi-area` layout). `vela makeFaMesh -allAreas` (and `-area-region`) builds every area listed in `constant/finite-area/regionProperties`. A shell with `area <name>` reads its mesh, faSchemes, faSolution, `faOptions.<area>` and fields under `finite-area/<area>/`. `hotRoomWithThermalShell.multi-area` matches v2606 to 3e-15 in the shells and 1e-8 in the gas over 5 steps with tight solver settings. Gate `v2606MultiAreaThermalShell`.
- topoSet takes OpenFOAM v2606's `patchDistanceToCell` (cells within a wall distance band from chosen patches) and `cylinderAnnulusToCell`, and `outerRadius` for a cylinder's radius on v2412 and later cases; a v2606 case's cylinder sources use v2606's distance formula.
- refineMesh takes OpenFOAM v2606's `coordinateSystem user` (per-cell directions from a cartesian or cylindrical system) and refines a mesh stored in a time directory, reading the cellSet from there, as a second refinement does.
- OpenFOAM v2606 `vibrationShell` cases now run. The shell's fields take v2606's names: `ws`, `h`, `ps` and `as` (or the names given by those entries), with the `suffixing` hint of `vibratingShellCoeffs` (no suffix by default, `_<region>` for `default` or `true`). The finite-area options are read from `constant/finite-area/faOptions` or `system/finite-area/faOptions` first, as v2606 does, and the solid needs only its mechanical properties. Cases written for v2412 are unchanged.
- The `valueAverage` function object supports OpenFOAM v2412's `windowType exact` (a moving window of stored values), and its log gives each mean's `delta` as v2412 does.
- `vela viewFactorsGen -parallel` (OpenFOAM v2412 and v2606 forms): view factors of a decomposed case, written per processor as OpenFOAM writes them (each processor's `F` rows, `globalFaceFaces` in global face numbers, and the `mapDist` of the faces it needs from the other processors). Decomposed radiation cases no longer need OpenFOAM to make their view factor files.

### Changed

- VoF runs that sweep in the multicolour order (GPU builds, and CPU builds above 25,000 cells) now solve the MULESCorr alpha predictor to 100x below the case's tolerance, with a notice. On OpenFOAM 14 DTCHull the drag then settles within 0.01% of OpenFOAM's instead of 0.6% away, for 1-2% more run time. `VELA_ALPHA_COLOUR_TOL=0` keeps the case's tolerance.
- CPU builds now run GAMG's Gauss-Seidel smoothing in OpenFOAM's natural cell order on matrices below 25,000 cells, like the other smoothers and preconditioners since the natural-order default. `VELA_NATURAL_DIC=0` restores the multicolour order. GPU builds don't change. The numerics docs also say how to get OpenFOAM's sweep order on one-sweep solves such as a VoF alpha predictor.
- `fieldAverage` continues the averages saved by an earlier run on a restart (each field's `totalIter`/`totalTime` from functionObjectProperties and the means written at the start time), as OpenFOAM v1912 and v2412 do unless `restartOnRestart` is on; it used to start averaging again.
- The GPU comparison workflow can mesh a tutorial with OpenFOAM's snappyHexMesh on the build runner (`tut:` options `snappy`, `geom=<file>`, `bg=<N>`), so 3-D cases such as motorBike can be benchmarked.

### Fixed

- `snappyHexMesh -parallel` on v1912 cases, and on cases without a version banner (read as v1912), takes the serial mesher, decomposed again, with its notice. Before, it meshed on each processor with v2412's steps (balancing and its log, among others), which gave a different mesh from v1912's without saying so.
- The AMI creation log of a cyclicACMI couple (createPatch, createBaffles, checkMesh) is computed from the unscaled face areas, as OpenFOAM builds it: partly covered faces were reported as covered.
- `vela createPatch` prints face centres in its duplicate-face warning at writePrecision, as OpenFOAM's stream does.
- v2412/v2606 `activePressureForceBaffleVelocity` with `forceBased no` averaged the pressure difference over the wall patch's current area (the v1912 rule); v2412 uses the cyclic's initial area, so results differed once the baffle had started to open.
- Decomposed runs of OpenFOAM v2412+ cases with a cyclicAMI pair split
  between processors compute the AMI as v2412's distributed AMI (each
  processor's own walk against the target faces near its source faces),
  not as one walk over the gathered pair: the weights now match OpenFOAM's
  decomposed run where the walk depends on the face order (the propeller
  tutorial's AMIWeights, ~200 faces before). v2606 AMIWeights.dat rows end
  without the trailing tab.
- `movingWallVelocity` with `backward` time derivatives on a moving mesh: the wall's normal velocity now comes from the backward mesh flux, which blends this step's mesh flux with the previous step's from the second step on (`fvc::meshPhi(U)`). Before, Vela used this step's flux alone, which put `movingCone` 3e-8 off v1912 and v2412 after two steps.
- `vela decomposePar` and the utilities that rewrite patch values (createBaffles, mapFields, mapFieldsPar, refineHexMesh, renumberMesh, setAlphaField, setExprFields, transformPoints) no longer stop on binary cases ("expected a number") when a patch value is written back as a list.
- `vela decomposePar` keeps a `fixedFluxPressure` patch's gradient and, as OpenFOAM's mapping constructor does, writes its value as the cells' values plus the gradient times the face-normal distance, from each processor mesh's own geometry; it used to write a zero gradient.
- `vela decomposePar` on v2412 cases leaves out a `cellDist` field, as v2412 does.
- `vela decomposePar`: processorCyclic patches are ordered as OpenFOAM orders them (toward a lower processor the neighbour side's cyclics first).
- `vela decomposePar` supports v2412's `random` method (with `agglom`), identical to v2412.
- `vela blockMesh` finds a `cyclicAMI` or `cyclicACMI` patch's neighbour from its `coupleGroup` when no `neighbourPatch` is given, as v2412 does.
- File names in Function1 entries (`<constant>/`, `<case>/`, `$FOAM_CASE/` and relative names) of decomposed runs refer to the complete case, as in OpenFOAM, not to the processor directory.
- `vela checkMesh -parallel` treats processor faces as coupled (the cell across from the neighbouring processor's mesh), so `-allGeometry` runs on decomposed meshes and the sets match OpenFOAM's; it writes a set on every processor when any processor finds one, uses OpenFOAM's parallel patch topology check (edge faces summed over the copies coupled through processor faces), counts the regions of the whole mesh, runs without a `constant/` in the case, and v2606's set names (cellDeterminant, faceVolumeRatio). The per-processor tools (checkMesh, topoSet, patchSummary, ...) now run on collated processor data (`processors<n>/`) in v2412 and later cases.
- `vela checkMesh` writes the two faces between the same pair of cells to upperTriangularFace, with OpenFOAM's "multiple inbetween faces" line (all versions).
- `checkMesh -parallel` (plain and `-noTopology`) reports what OpenFOAM's decomposed checkMesh does: the whole mesh, with points, faces, patch points and openness summed over the processors and the per-version patch section, instead of processor 0's report.
- Coupled wall temperature conditions read `thicknessLayers` and `kappaLayers` in the form OpenFOAM writes them back (`List<scalar> 1(0.003)`), as found in every written time and every decomposed case. Before, that form gave a wrong contact resistance without a warning (windshieldDefrost restart: cabin wall temperature 4.7e-4 K off).
- Multi-region (chtMultiRegionFoam) fluid regions no longer move p to `pRefValue` at start-up when p_rgh has no fixed level. OpenFOAM's chtMultiRegionFoam keeps the file's p, so a restart of a closed v2412 region from a later time (snappyMultiRegionHeater, for example) was up to 2e-2 off in U. buoyantPimpleFoam cases keep the shift.
- Multi-region heat transfer (v2412/v2606 `chtMultiRegionFoam`): coupled walls with `thermalInertia true` now take the previous wall temperature of the first time step from the start time's files, as OpenFOAM does. Restarted runs (for example `externalSolarLoad` from a written time) were up to 6e-5 K off OpenFOAM's restart in the wall temperature after one step, and 1e-7 in the air velocity after five; uninterrupted runs were not affected.
- Multi-region runs (v1912/v2412 chtMultiRegionFoam and its variants, OpenFOAM 13/14 foamMultiRun) never listed keywords that nothing read, so a misspelt or unsupported setting in any region's files went unnoticed and `-strict` did not stop on it. They now report them like single-region runs. Keywords OpenFOAM ignores too (a region's own nOuterCorrectors, a solid's nCorrectors, model dictionaries the tutorials keep for models they do not select, state written for mixed-type wall temperatures) are only counted.
- OpenFOAM 13/14 steady foamMultiRun cases now run the top-level PIMPLE nOuterCorrectors outer loop, as OpenFOAM does in steady (SIMPLE-mode) runs; Vela ran one. The circuit-board case with nOuterCorrectors 2 was 2.9 K off.
- A dictionary read twice (the multi-region controlDict, for example) kept only the second read's record of what was used, and quoted function-object names lost theirs, which made used entries look unread.
- OpenFOAM v2412 `chtMultiRegionFoam` cases: a fluid region's velocity boundary conditions are now updated before its turbulence model starts, as v2412 does by building the momentum matrix first. With a `pressureInletOutletVelocity` patch, the first turbulent viscosity on its inflow faces was off (windshieldDefrost restart: exterior `nut` 1.5e-3 off).
- Collated cloud files: an empty compact field block written as its empty list alone (`0()`, OpenFOAM v2412's block for a processor without particles) is read as empty. The v2412 IO/fileHandler tutorial's distributed multiCollated restart now runs.
- v2412 `interCondensatingEvaporatingFoam` now corrects the flux at the start as OpenFOAM v2412 does (`initCorrectPhi.H`), so a restart continues like OpenFOAM's restart. Before, a restarted condensatingVessel was 2.5e-2 off in alpha and U. v1912 cases are unchanged.
- A restart of a multi-species case no longer stops when `Ydefault` is missing from the restart time: as in OpenFOAM, it is also looked for in `constant` and `0`.
- `continuityError`: the cumulative error sums the write times only, and in OpenFOAM v1912 or v2412 cases is kept in functionObjectProperties and carried on by a restart, as OpenFOAM does.
- Moving meshes: correctPhi now solves its last non-orthogonal pass with `pcorrFinal` in v1912, v2412 and v2606 cases, as OpenFOAM does (OpenFOAM 13 and 14 keep `pcorr`). Cases with different `pcorr` and `pcorrFinal` settings no longer differ.
- Gradients' values on cyclic, cyclicAMI and processor patches are
  OpenFOAM's coupled patch values, the weighted average of the cell
  gradients on both sides (they used the wall formula). Written gradient
  fields and the function objects built on them (Q, vorticity, ...) now
  match OpenFOAM there. For v2412+ cases Q and vorticity re-evaluate their
  cyclic/cyclicAMI values from their cell values, as v2306+ do: Q on the
  propeller tutorial's AMI patches is identical to v2606's.
- `-postProcess -funcs '(Q "grad(U)")'`: quoted entries are one function,
  as OpenFOAM reads them.
- `vela createZeroDirectory` no longer refuses binary-format decomposed cases whose processor patches carry `matchTolerance`; it writes them as OpenFOAM does.
- `vela decomposePar` with v2412 or later case files: a uniformFixedValue patch field whose uniformValue is an expression is written back as v2412 writes it instead of being evaluated (the v2606 squareBendLiq tutorial).
- Decomposed runs: `forces`/`forceCoeffs` `writeFields` is no longer refused (each processor writes its own force and moment fields, as OpenFOAM does).
- Decomposed v1912/v2412 runs write `uniform/functionObjects/functionObjectProperties` in every processor directory, not only processor0, so a restarted `fieldAverage` carries on from its totals on every processor (the other processors started again, and the run stopped with an MPI error).
- Decomposed runs sum cell gradients (Gauss), surface sums and the Courant sums in OpenFOAM's face order, with processor faces after the cell's wall faces. Wall cells beside a processor face differed by round-off that a limitedLinear limiter could amplify on ties (k 1e-5 off OpenFOAM 13 in a decomposed kEpsilon case; now 5e-14).
- Decomposed runs with a Laplacian mesh-motion solver: after the point conditions, the points shared between processors take the copy of largest magnitude, as OpenFOAM's pointConstraints does. A point on a fixed-value patch on one processor and on another patch on the other (waveMakerMultiPaddlePiston, where bottom1 meets bottom2 at the processor cut) kept different displacements on the two processors, so the processor meshes no longer matched; it now matches OpenFOAM's decomposed run.
- Decomposed runs of moving wedge (axisymmetric) meshes: the wedge point correction and the wedge and symmetryPlane point constraints now use the patch normal averaged over all processors, as OpenFOAM does. Each processor used its own average, which tilted the moved points by 1e-8 (decomposed `movingCone`: meshPhi 1.3e-8 and p 4e-8 off after 3 steps, now 1e-12).
- DPMFoam and MPPICFoam on moving meshes no longer re-evaluate the carrier velocity's moving walls right after the motion when `correctPhi` is off. OpenFOAM updates only a field named `U` there, so `U.air` keeps its old wall values until it is next corrected, and the parcels see those.
- `vela dsmcInitialise` writes its log as OpenFOAM does: no solver set-up
  lines, the cloud's construction after "Initialising dsmc for Time", and the
  execution time at the end.
- Function objects in OpenFOAM v1912/v2412 cases execute before writing when their write control fires on a step their execute control does not, as OpenFOAM's timeControl does (vortexShed's Curle tables now get a row every step).
- `fieldAverage` logs as OpenFOAM v1912 and v2412 do: the "Reading/initialising field" lines at its first averaging step, "Calculating averages" at every step, "Writing average fields" at write times, and "Restarting averaging for fields" when no restart option is set. It also writes each field's `totalIter` and `totalTime` to `functionObjectProperties`, which decomposed runs now write on every processor.
- `dsmcFields` in v2412 cases logs v2412's message when `rhoNMean` is too small, with the minimum over all processors.
- `fieldAverage` `prime2Mean` rounds `sqr(x)` before the product with the weight, as OpenFOAM: the variances now match OpenFOAM's to the last bit (DMD of them amplified the difference).
- `yPlus` stores its field and computes it at every execution, as OpenFOAM: later function objects read its current values.
- `Lambda2` in OpenFOAM v2412 and later cases is the middle eigenvalue of
  symm(S&S + W&W) (v1912 and OpenFOAM 13: minus it), with v2412's
  symmTensor eigenvalues; `flowType` adds SMALL to the denominator and sums
  the magnitudes in OpenFOAM's order, as every version does; the cyclic and
  cyclicAMI patch values of `enstrophy`, `mag`, `magSqr`, `add`, `subtract`,
  `Lambda2`, `flowType` and the other field operations are evaluated again
  from their cell values in v2412 cases, as v2306+ do.
- GPU builds: fieldAverage means now round each product as OpenFOAM does, so they match OpenFOAM bit for bit (seen on decomposed dsmcFoam's momentumMean).
- `CourantNo`, `PecletNo`, `streamFunction` and `Q` read OpenFOAM's
  `field` keyword (the flux or velocity they work on), and `reference`
  counts its `offset` as read before its first execution.
- `vela makeFaMesh -parallel` (v2412+): the area mesh of an already decomposed case (collated or not), as OpenFOAM's parallel run writes it: serial area mesh in ASCII, processor area meshes and addressing in faMeshReconstructor's order, decomposed start-time area fields, and the same log. v2606 filmPanel0, cylinder, planeTransport and sphereTransport give identical files.
- v2606 finite-area `edgeProcAddressing` carries the edge direction (edge + 1, negated on the neighbour side) in decomposePar and makeFaMesh output; reconstructPar decodes it. `inletOutlet` area patch fields default to the flux `phis` in v2606.
- Decomposed finite-area runs: PBiCG took the wrong transposed coupling across processor edges (asymmetric equations stopped converging once the solution reached a processor edge); v2412+ cases now use v2412's processor-edge weights, delta coefficients and correction vectors, and sphereSurfactantFoam evaluates the processor values of `Us`. planeTransport and sphereTransport in parallel now match v2606 (gate `finiteAreaParallel2606`).
- `vela redistributePar -no-finite-area` (v2412+); redistributing a decomposed finite-area mesh to another processor count is refused instead of dropping the area mesh.
- `fixedMean` on a decomposed case no longer hangs at start-up when some processors hold no faces of the patch: every processor now decides from the `value` entry (an empty list counts) whether to evaluate the mean at construction, as OpenFOAM does. The v2412 helmholtzResonance tutorial runs on 4 processors.
- Solvers write face fluxes (`phi`, `meshPhi`, `alphaPhi0`, `phiHbyA`, ...) with OpenFOAM's `oriented oriented;` line in v1912 and v2412 cases, as OpenFOAM does; OpenFOAM 13 cases keep its form without it. Only the Euler-Euler solvers wrote it before.
- Clouds in v2412 cases write `kinematicCloud:rhokTrans` and the parcels' `UCorrect` as v2412 does (v2412 reads `UCorrect` on restart, so its solvers can now restart from VelaCFD's clouds), with v2412's file header, DimensionedField layout, uniform-list and positions layouts, and kinematicParcelFoam's parcel class `basicKinematicParcel`.
- OpenFOAM 13/14 function objects: `yPlus` writes its start-time row, `surfaces` reads `cuttingPlane` as `cutPlane`, `volFieldValue`/`surfaceFieldValue` `CoV` divides as OpenFOAM does (0/0 at the start row), the time window is read from `startTime`/`endTime` and only for objects with an execute or write control, ends exactly at `endTime`, also holds back the start-time row, and a table file goes in the time directory of its first write.
- v2412 `forces`/`forceCoeffs` `writeFields` write `force`, `moment`, `forceCoeff` and `momentCoeff` without the `<name>:` prefix (`useNamePrefix false`).
- `vela foamDictionary` keeps the release of a v2412-or-later case in the banner of the files it rewrites, so tools run after it on `system/controlDict` no longer fall back to v1912 rules (headers, forms).
- `vela moveDynamicMesh` no longer reads `MRFProperties` or `fvOptions` (OpenFOAM's utility reads neither; a rotorDisk source on a zone that topoSet makes later stopped it).
- `vela foamDictionary` in OpenFOAM 13/14 cases keeps a `$name;` entry as written when it rewrites a file (it used to expand it), writes OpenFOAM 14's new header for `-output`, merges `-entry <dict> -merge '{...}'`, and accepts `-includes` for files without includes.
- `vela mapFields` takes a relative source case from the working directory in v1912 and v2412 cases too, as OpenFOAM does (`mapFields cavity -case cavityClipped` from their parent failed).
- `vela checkMesh` prints `Time = 0s` in OpenFOAM 13/14 cases, as they do, and `vela topoSet` fails on action `subtract` there, as OpenFOAM 13/14 do (they name it `delete`). The utility settings gate now compares `Time =` log lines, which it skipped before.
- OpenFOAM 13/14 cases use their own release's `setConstraintTypes` (with the non-conformal types) even when `WM_PROJECT_DIR` names another OpenFOAM; dam-break restarts read the alpha flux under the names earlier Vela versions wrote; `reconstructPar` reconstructs clouds whose barycentric positions file stands in for coordinates again.
- OpenFOAM 13/14 `coupledTemperature` walls are written as OpenFOAM writes them: `refValue`, `refGradient`, `valueFraction` and `value` first, then the condition's own entries (OpenFOAM 14's `h` with a dimensioned `kappa` and typed layer lists).
- OpenFOAM 13/14 cases restart with Crank-Nicolson both ways between Vela and OpenFOAM: Vela writes and reads OpenFOAM's names for the old-time state (`CrankNicolson:ddt0(U)`, `CrankNicolson:ddtCorrDdt0(...)`, `CrankNicolson:meshPhi0`, `Vc0`, `alphaPhi.<phase>`), and still reads the names it wrote before. It also writes `Uf_0` from the step OpenFOAM does, and follows OpenFOAM's first old levels of epsilon/omega (after the wall function) and of the VoF density on a restart. Patches of type `internal` are written as such.
- Decomposed OpenFOAM 13/14 runs with k-epsilon (and the models sharing its wall function) or kOmegaSST now match OpenFOAM's own decomposed runs: epsilon's and omega's processor values stay those of the last solve while the wall functions change the wall cells, and kOmegaSST's F1 takes the neighbour cell's wall distance on processor faces. A decomposed pitzDaily went from 1e-6 (k-epsilon) and 1e-7 (kOmegaSST) to 1e-10; the OpenFOAM 13 RAS gate has decomposed cases.
- `foamToVTK` in OpenFOAM 13 cases writes OpenFOAM 13's legacy VTK files (`VTK/<case>_<index>.vtk`, one file per patch, face zone and `-allPatches`, ascii or big-endian binary, polyhedra split or written whole) with OpenFOAM 13's options and log, instead of v2412's XML files. Lagrangian clouds are not written yet (a notice says so), and faces of more than four points of split polyhedra are triangulated differently from OpenFOAM 13 (also with a notice).
- OpenFOAM 13/14 dynamicMeshDict entries that only a `#calc` or `$`
  expansion of the same file reads (a floating body's `rho` in `mass #calc
  "$rho*cmptProduct($<vector>L)"`) are no longer reported unread when the
  mover is read again in its translated form: `-strict` runs OpenFOAM 14's
  floatingObjectWaves.
- Lagrangian parcels get OpenFOAM's ids: in OpenFOAM 13 and 14 cases a new parcel without an injector `injectorID` takes `constantProperties/parcelTypeId` as its typeId (OpenFOAM's checkParcelProperties; v1912 and v2412 keep -1). In OpenFOAM 13 and 14 cases, spray parcels record their injection model's index as `injector`, and the second cloud of a clouds fvModel keeps the particle count that its own construction left, since OpenFOAM's one particle counter restarts at each cloud. OpenFOAM 14's aachenBomb and simplifiedSiwek clouds now match.
- OpenFOAM 13/14 cases: point values next to non-conformal couples (iso surfaces, cellPoint sampling) now follow OpenFOAM 13/14, weighing the cells on both sides of the couple by the coupled share of each face, instead of treating the couple's faces as walls (rotatingCube's iso surface was up to 0.13 off in alpha there).
- Decomposed OpenFOAM 13, 14 and v2412 cases: a processor patch read without values (no `value` entry, as `setConstraintTypes` and `decomposePar -copyZero` leave it, or a `zonal` internal field) now starts with its own cells' values and keeps them until the field is first evaluated, as OpenFOAM does. Before, Vela exchanged the neighbour values at once, so the first high-order volume-fraction flux across a processor cut lying on an interface differed (1.4e-2 in U on one rank of the 1M-cell OpenFOAM 14 `mixerVessel`).
- OpenFOAM 13 and 14 cases: realizableKE and Spalart-Allmaras now use those
  versions' SMALL (DBL_EPSILON, not v1912's 1e-15) in their strain and
  vorticity clips. Where the strain is weak, as at the outlet of OpenFOAM 14's
  oscillatingInlet tutorial, nut differed from OpenFOAM by 1.5e-8; it now
  matches to round-off. New gate of14OscillatingInlet.
- OpenFOAM 13 and 14 cases with Spalart-Allmaras: nut is now the new nuTilda
  times the fv1 of the nuTilda before the solve, as those versions compute it
  (v1912 and v2412 recompute fv1). OpenFOAM 14's airFoil2D matched only to
  4.6e-10 in nut after one iteration; it now matches to round-off.
- OpenFOAM 13/14 cases: `surfaceFieldValue`, `volFieldValue`, `residuals`, `probes`, `sets`, `heatFlux` and `specieFlux` now also execute and write at the start time, as OpenFOAM 13/14 do (`executeAtStart` defaults to on there), so their `.dat` files get the same first row.
- Residual logs record tensor solves (such as the Maxwell model's `sigma`) under their own field name instead of `U`.
- OpenFOAM 13/14's `#ifeq (<a> <b>)` and `#if (<switch>)` with the operands in parentheses were always read as false, so cases such as OpenFOAM 14's `incompressibleFluid/cylinder` silently took the `#else` branch. Both forms are now read.
- OpenFOAM 14's `semiPermeableBaffleMassFraction` keeps a `neighbourPatch` entry that OpenFOAM 14 does not read; it no longer gives an unread notice.
- Function objects' `timeStart`/`timeEnd` take OpenFOAM's half time step
  either side, so an object whose `timeEnd` is the end time runs at the end
  time (it was skipped when the summed time came out a bit past it).
- Function object tables honour the object's own `writePrecision`
  (OpenFOAM writeFile), not only the controlDict's. `AMIWeights` reads
  `writeToFile` and `useUserTime`, and `Q` in v2412 cases reads its
  velocity name from `field` (v1912: `U`).
- `vela checkMesh` follows fvSchemes `geometry { type highAspectRatio; }` (OpenFOAM v2006 and later): face and cell centres blended towards their averages by the cell aspect ratio, so its report, sets and fields match OpenFOAM's (airfoilWithLayers). Other geometry types, and any geometry other than `basic` in snappyHexMesh and the solvers, are refused; they were ignored before.
- A GAMG solve that diverges is now repeated by PCG (symmetric matrices) or PBiCGStab (asymmetric) with OpenFOAM's sequential DIC/DILU and the same controls, with a notice. VelaCFD's GAMG smooths with multicolour Gauss-Seidel, and on strongly asymmetric matrices this can diverge where OpenFOAM's DILU smoother converges: the transonic pressure of the OpenFOAM 14 `fluid/squareBend` tutorial reached 1e44 at the second iteration and the run stopped. A GAMG solve capped by maxIter that still lowers its residual stays GAMG, so fixed cycle counts are kept.
- Notices raised after the first iteration, such as a repeated solve, are now printed at the end of the run. Before, they were only counted.
- GPU builds: v2412 sprayFoam cases with cloud-number functions (ReynoldsNumber, WeberNumber, ...) no longer stop with "a device-only kernel ran inside a mem::HostScope". The particle-cloud kernels are compiled without fused multiply-adds, so a parcel on a face goes to the same cell as in CPU builds (it could land in the other cell before, which changed the cloud's tracking, collisions and sources).
- GPU runs: TVD-limited convection schemes (limitedLinear, vanLeer, ...) no longer pick a different limiter from CPU runs and OpenFOAM at faces whose two cells hold equal values. There the limiter follows the sign of a gradient projection that cancels to round-off, and the GPU's fused multiply-adds flipped it (v2412 overset rotatingSquare differed by 6e-2 in U after one step).
- Field files whose `FoamFile` header has several tokens in `location`
  (left by the hotBoxes tutorial's Allrun.pre in the wall-film fields) are
  read, as OpenFOAM reads them; VelaCFD stopped with "unexpected trailing
  tokens".
- `chtMultiRegionFoam` and `chtMultiRegionSimpleFoam` (v1912, v2412): `frozenFlow yes` in a fluid region's PIMPLE or SIMPLE dictionary was ignored, so the region's flow was solved anyway. The region now solves only its energy, as in OpenFOAM.
- v2412 `chtMultiRegionFoam`: a solid region's `nNonOrthogonalCorrectors` made VelaCFD solve the solid energy more than once per outer corrector. v2412 reads the entry but solves once, and VelaCFD now does the same (heater temperature was 1e-4 of its rise off).
- v2412 `compressible::thermalShell`: the shell evolved only once per time step. v2412 evolves it at every update of the wall, so again in each outer corrector. With linearUpwind or TVD schemes for the energy, the energy gradient also used the previous wall energy. Both now follow v2412 (hotRoomWithThermalShell with 3 outer correctors and linearUpwind energy was 9e-3 of its temperature rise off).
- v2412 cases: `manualInjection` ends at SOI + SMALL and the pair-collision interaction lists follow v2412's hash-set sizing, so the hopper tutorial's parcels and collision records match v2412's serial run.
- GPU builds: the `advectionDiffusion` and `Poisson` wall distances, v2412
  `overRhoSimpleFoam` with density relaxation and `adjointOptimisationFoam` read
  GPU memory from the CPU. They now work on GPU memory or on copies; the
  adjoint solver uses memory shared by CPU and GPU, which is slower.
- `flowRateInletVelocity` with an OpenFOAM 13 `profile` runs in decomposed cases: the wall distance over the patch is computed on the whole patch (with each processor's wall edges, as OpenFOAM syncs them) and normalised by the patch's global maximum; the face centres now use the solver's face numbering.
- interIsoFoam porosity (OpenFOAM v2412) no longer needs `JensenEtAl2014Coeffs` on a frozen flow, where v2412 never reads it (discInConstantPorousFlow).
- The ISAT chemistry table of v1912 and v2412 TDAC cases takes the same
  decision as OpenFOAM's in every cell (add, grow or retrieve). It was an
  approximate table whose results agreed only to about the tolerance.
- v2412 reacting cases limit the equilibrium constants of reversible
  reactions as v2412 does (at VSMALL, not v1912's 1e-6). HO2 in DLR_A_LTS was
  up to 23% off.
- OpenFOAM 13 and 14 `absorptionEmissionModel greyMean` ignores `EhrrCoeff`,
  which only greyMeanCombustion and greyMeanReaction use.
- Decomposed v2412 interIsoFoam runs could hang: the isoAdvector bounding passes stopped on each processor by its own alpha extrema, not the global ones (v2412's gMax/gMin), so processors could disagree on the number of passes and wait on each other forever. Gate interIsoV2412 has a decomposed isoSlosh case.
- Laplacian-family mesh motion solvers (displacementLaplacian and others with an inverseDistance diffusivity) read their freed mesh context when the solver was destroyed at the end of a run (found by AddressSanitizer). Came with the shared motion wall distance in 0.12 pre-releases.
- Layer addition now starts when the thickest layer-cell edge passes `maxLayerThickness`, and removal when the thinnest passes `minLayerThickness`, while the mean thickness moves that way, as OpenFOAM decides. It used the mean thickness for both, which gives the same answer only when the layer has one thickness.
- `mapFields` takes a relative source case from the working directory in v1912 cases too, as OpenFOAM does (it looked under `-case`, so the cavity tutorial's `mapFields cavity -case cavityFine` failed).
- `vela mapFields` maps onto the target's `startTime` when its time directory does not exist yet (reading the target fields from the latest earlier time, as OpenFOAM does), instead of the closest existing time: the v1912 icoFoam cavity tutorial's cavityGrade step now matches OpenFOAM.
- `midPoint` and `midPointAndFace` sample sets take the midpoint of the two crossing points as vectors, as OpenFOAM does (one coordinate could differ in its last digits).
- A solver run whose `startTime` names no time directory now stops with an error, as OpenFOAM does, instead of starting from the closest time.
- OpenFOAM v2412 cases: `movingWallVelocity` takes the old face centres
  as OpenFOAM's `face::centre` of the old points, so a wall at rest gets
  OpenFOAM's round-off wall velocity; on an open atmosphere that round-off
  decides inflow or outflow in the first step (floatingObject). v1912 does
  the same but stays on the mesh face centres for now (see
  docs/openfoam-versions.md).
- Decomposed OpenFOAM 13/14 VoF runs: the MULES limiter on processor faces now takes each side's own limiter (chosen by that side's own correction flux) and keeps the smaller, as OpenFOAM does. It differed where the two sides' high-order fluxes disagree (processor values not yet evaluated), e.g. on the processor cuts of the OpenFOAM 14 mixerVessel.
- multiValveEngine: an OpenFOAM 13 non-conformal couple's original patches that a moving run takes as cyclicAMI pairs (movingMesh, XiFluid) stay static patches of the piston and valves; the exhaust valve of engine2Valve2D moved up to 9 mm wrong after its port opened.
- decomposePar and the decomposed OpenFOAM 13 refiner stitch non-conformal couples that are not stitched yet (no fvMesh/polyFaces), so that each processor gets its nonConformalProcessorCyclic patches.
- Decomposed runs of the OpenFOAM 13 cloud solvers on meshes with moving non-conformal couples now stop with a named refusal instead of a confusing error about the undecomposed mesh.
- OpenFOAM 13/14 cases with non-conformal couples: a cell's Gauss gradient now sums its couple faces in OpenFOAM's fvMesh patch order (after the original patch's remaining faces). On uniform fields the old order changed the sign of the round-off, which flipped TVD and multivariate limiters; engine2Valve2D now matches OpenFOAM 13 to 4e-10 at 5 CAD, down from 4e-3.
- meshToMesh topology changes onto a mesh identical to the current one map the fields unchanged, as OpenFOAM does.
- Decomposed `correctMeshPhi yes` on moving non-conformal couples now also corrects the cells around processor-face edges that belong to another processor's original couple faces, as OpenFOAM 13/14 do. The mesh-flux correction matrix now matches OpenFOAM exactly on every processor (OF14 mixerVessel phi went from 3.7e-3 to 1.6e-7 relative).
- Decomposed runs write each VelaCFD notice line in one piece, so another processor's output can no longer split it in the log.
- OpenFOAM 13 and 14 multiphaseEuler cases: AttouFerschneider drag's gas-liquid viscous term uses E1, as OpenFOAM 13 does since its 20260407 package and OpenFOAM 14 does (Vela used E2, as v1912, v2412 and older OpenFOAM 13 packages do). With stationary phases, the moving phase fractions are also clipped to the void fraction on boundary faces (`alpha = min(alpha, alphaVoid)`). The of13EulerStationaryBed references are regenerated with the current OpenFOAM 13 package.
- OpenFOAM 13/14 cases: `uniform/rigidBodyMotionState` is now written with OpenFOAM's blank lines (one after the header, two before the end line). Vela wrote two extra blank lines at each end.
- OpenFOAM 13 Lagrangian clouds (kinematicParticleCloud, parcel clouds) now restart from the particles of the start time, with the injection's and turbulent dispersion's stored generator states and the cloudSurfaceDistribution sums (were refused; the surface distributions' restart check looked in the wrong folder, so they would have started from zero). A distribution with weight fields stops on restart as OpenFOAM 13 does.
- `vela decomposePar` splits an OpenFOAM 13 cloud that already holds particles over the processors as OpenFOAM 13 does (was refused), and reads its own written vector `uniformFixedValue` sources.
- OpenFOAM 13 clouds: the `cloud` type no longer collides parcels (only `collidingCloud` does), and on a moving mesh the wall interaction no longer takes the wall's tangential velocity from U, as OpenFOAM 13 does.
- OpenFOAM 13/14 Crank-Nicolson cases: each ddt0 now advances once per time step, and the compressible and buoyant modules' ddt0(p) starts in the first step, as OpenFOAM 13 and 14 do (they have no createDpdt.H). Compressible and buoyant Crank-Nicolson cases such as angledDuct and hotRoom were up to 1e-1 off; now 1e-11.
- OpenFOAM 13/14 VoF cases with a Function1 for the alpha sub-cycles (capillaryRise's `nSubCycles polynomial (0 4)`) and CrankNicolson: the sub-cycle count is checked against CrankNicolson when it is evaluated, at each step, as OpenFOAM does; VelaCFD refused these cases at start-up.
- OpenFOAM 13/14 multicomponent restarts with CrankNicolson: the species' `CrankNicolson:ddt0(rho,<specie>)` states are read back, so the species do not restart cold.
- OpenFOAM 13 engine cases with a meshToMesh topology changer (XiFluid engine2Valve2D) now run decomposed: the new processor meshes are swapped in with the fields mapped on the undecomposed meshes, the multiValveEngine mover and the flowRateInletVelocity profiles use distances over the whole mesh, and the zonesGenerator zones of the case's constant directory are made on the processor meshes. They match OpenFOAM 13 on 4 and 8 processors.
- OpenFOAM 13 boundary conditions read their functions of time in the time's user unit: a table without units in an engine case (as decomposePar writes it) has crank-angle arguments. Before, a decomposed engine case's uniformTotalPressure and flowRateInletVelocity tables were read in seconds.
- A meshToMesh swap in a serial run lost its boundary conditions (the new mesh was moved away before the fields were mapped).
- `vela reconstructParMesh` keeps OpenFOAM 13 non-conformal couples (it wrote them as `cyclicAMI` pairs) and reads OpenFOAM 13's `inGroups List<word> 1(...)` form (it wrote `List<word>` as a group, which OpenFOAM 13 cannot read). Decomposed OpenFOAM 13 cases with non-conformal couples no longer stop on a missing `nonConformalProcessorCyclic` field entry.
- Decomposed OpenFOAM 13 runs with moving non-conformal couples now write each processor's `<time>/fvMesh/polyFaces`, with OpenFOAM 13's face order on couples between regions (blocks by the neighbour cell's processor, `procOffsets`), so OpenFOAM 13's `reconstructPar` and post-processing read VelaCFD's decomposed results.
- OpenFOAM 13 `foamMultiRun` cases with moving non-conformal couples between regions (`nonConformalMappedWall`, such as the notchedRoller tutorial) now run decomposed: every processor stitches the whole region and keeps its own faces, solid regions move their couples too, and the patch values of the couples (the eddy viscosity included) follow the new stitch after a move, as in serial runs.
- The built-in `caseDicts/setConstraintTypes` now has OpenFOAM 13's `nonConformalProcessorCyclic` entry, so decomposed OpenFOAM 13 cases read without an OpenFOAM installation.
- OpenFOAM 13/14 and v1912 decomposed kOmegaSST: omega's processor values keep their last evaluation while the omega wall function sets the wall cells, as for epsilon, so the omega equation's limiter and gradients see the old wall-cell values across the processor patch (3-D step on 2 processes: omega 4e-3 -> 1e-10 against OpenFOAM 13).
- OpenFOAM 13 `incompressibleDriftFlux` restarts read the stored `Udm`, which OpenFOAM 13 uses in the first alpha solve. Before, VelaCFD started from zero, and the restart ended up 4e-3 off in alpha.
- The OpenFOAM 13 multiphaseEuler debug dump (`VELA_OF13_DEBUG`) no longer reads device memory from the host on GPU builds.
- OpenFOAM 13/14 multiphaseEuler cases with a stationary phase (packed beds, phaseSurfaceBoiling) no longer go to NaN when decomposed: the void fraction's upwind value across processor faces now comes from the neighbour processor's cells. Both splits of the bed gate case match the serial OpenFOAM 13 result. OpenFOAM 13's own run on one of the splits differs from its serial run by 1e-3.
- `vela createExternalCoupledPatchGeometry` on an OpenFOAM 13 or 14 case now takes a field name, as those versions do, and writes the collated `patchPoints` and `patchFaces` (one `# Patch: <name>` block per externalCoupled patch) into the first patch's `commsDir`. It used to write OpenFOAM v1912's per-group layout, which the OpenFOAM 13/14 externalCoupledCavity tutorial's external script can't read.
- OpenFOAM 13/14 film regions in decomposed runs: the film pressure on processor faces now lags as in OpenFOAM's own decomposed runs (its processor values are sent before the fluid's pressure is mapped in). Before, VelaCFD used the current values, and the film velocity next to processor faces differed from OpenFOAM's 2-processor run from the first step (splashPanel 3e-6 m/s, now 1e-15). Gate `foundationVoFFilm` now compares its 2 and 4-processor runs with OpenFOAM 13's own, and `foundationFilmClouds` tightens its 2-processor tolerance from 1e-7 to 1e-9.
- OpenFOAM 13 and 14 cases now get the forces and forceCoeffs files those versions write: `forces.dat` with `forces(pressure viscous)` and `moments(pressure viscous)` columns (porous parts only with porosity) and `forces_bins.dat`, `forceCoeffs.dat` with Cm about `pitchAxis`, Cd, Cl, Cl(f), Cl(r) and `forceCoeffs_bins.dat`, each with a row at the start time and the OpenFOAM 13/14 log. They were written in OpenFOAM v1912's force.dat/moment.dat/coefficient.dat layout.
- Sampled `patch` surfaces on OpenFOAM 13 and 14 meshes with non-conformal couples no longer crash when the patch selection also matches the couples' own patches (`patchSurface(patch=".*(Walls|NonCouple)")` in ballValve). As in OpenFOAM, a patch contributes its poly faces, and the stitched couples have none. The ballValve patch surface is now byte-identical to OpenFOAM 14's.
- OpenFOAM 13 cases on moving meshes run decomposed with `correctPhi`: the
  mesh-motion flux correction (pcorr) is pinned at the pressure reference
  cell on one process, as OpenFOAM 13 does, not at the first cell of every
  process (which gave results that depended on the decomposition, 1e-6
  relative).
- OpenFOAM 13/14 multiphaseEuler: the `phaseForces` function object no longer stops a run whose phase is in more than one phase pair (OpenFOAM 13 `multiphaseEuler/bubblePipe`); each force is summed over the pairs. Its fields now follow OpenFOAM 13's definitions: lift and wall lubrication with OpenFOAM's sign, the virtual mass coefficient with the residual phase fraction and the substantive derivatives of the step's final velocities, and the turbulent dispersion force as `D grad(alpha_other/(alpha + alpha_other))`. The v1912 dialect is unchanged.
- `pressureInletOutletParSlipVelocity` takes its snGrad from its coefficients, as OpenFOAM's mixed condition, also before the next evaluation (a face whose flux had just turned inward gave a 1e-6 velocity gap on moving meshes).
- `waveSurfacePressure` in OpenFOAM 13 cases multiplies by the patch density and stores the old zeta once in the first time step.
- The `power` function object writes its scale in its file header with six significant digits (`[x 1e-09]`), as OpenFOAM does, whatever the write precision.
- `vela reconstructPar` now joins OpenFOAM 13 clouds (barycentric `positions`) as OpenFOAM 13 does: the processors' particles in processor order, the cell, tet face and tet point mapped to the whole mesh, every field by class, uniform lists as `N{value}`, and the same log. Before, OpenFOAM 13 clouds were left on the processors.
- OpenFOAM 13 refiner cases with `moveMeshOuterCorrectors yes`: the flux
  after a refinement is rebuilt from `Uf` and corrected again in every
  outer corrector, as OpenFOAM 13 does (v1912 and v2412 cases still
  correct it once).
- OpenFOAM 13 `noSlip` on a moving mesh follows the mesh's motion normal
  to the wall (`U = n meshPhi/|Sf|`). Before, it was held at zero. A coarse
  `floatingObject`, whose mover reaches the tank walls, now matches
  OpenFOAM 13 to 5e-8 over 20 steps, with 21 refinements and unrefinements
  (it was 7e-4 after the first one).
- Decomposed OpenFOAM 13 refiner runs: after an unrefinement the face
  velocity `Uf` of a merged processor face is interpolated again on both
  sides, as in a serial run (only the side holding the merged cell found the
  face touched, so the other kept its mapped value; up to 1% in `U` a step
  later). `vela reconstructPar` refuses by name the times of a decomposed
  run whose meshes the refiner changed.
- Decomposed OpenFOAM 13 refiner runs: the face velocity `Uf` on processor
  faces a change touches is interpolated with the cell across, mapped
  fluxes keep their sign where a processor orients a face against the
  whole mesh, the processor patches are evaluated after a change (v1912's
  stale mapped values are kept for v1912 cases only), and the point maps,
  split points and master faces of a change reach each processor. These
  runs now match the serial ones.
- OpenFOAM 13 cases with a `rigidBodyMotion` mesh mover now move the points next to the body the way OpenFOAM 13 does, through the quaternion of the body's transformation. Before, Vela applied the rotation matrix directly. When a body's `transform` is written with rounded entries and so is not quite orthogonal, as in the `planingHullW3` tutorial, this moved those points up to about 3e-11 m away from OpenFOAM 13's.
- OpenFOAM 13 `incompressibleVoF` runs OpenFOAM 13's `interfaceCompression`
  scheme and MULES instead of v1912's compression flux, and a single
  `rigidBodyMotion` body moves the mesh points with OpenFOAM 13's septernion
  interpolation: a floating box now matches OpenFOAM 13 to round-off.
- OpenFOAM 13 refiner: candidates need an error above zero (cells exactly at a refinement level were candidates), and after an unrefinement the pressure's symmetry-plane and zeroGradient faces keep their mapped values until the pressure solve.
- OpenFOAM 13 `sets` in decomposed runs now support `interpolationScheme cellPointFace` (processor faces take the neighbouring processor's cell value, as OpenFOAM 13 does) and ordered `points` sets tracked across processors. Unordered `points` sets no longer crash in decomposed runs.
- OpenFOAM 13/14 utilities write `omegaWallFunction`/`epsilonWallFunction` in their typed form (`beta1` and `blended` first, with the patch-internal value) only when the case loads a library, through controlDict `libs` or a patch `libs` entry. Otherwise they are written as read, because OpenFOAM's own utilities treat them as generic patch fields.
- OpenFOAM 13/14 restarts with a backward ddt read and write `<specie>_0` for the solved species (multicomponent, and XiFluid's `b`), and XiFluid's unburnt energy takes OpenFOAM 13's Euler first step on a restart. Before, restarted flames ended up up to 1e-1 off OpenFOAM's own restart.
- Serial OpenFOAM 13 runs with moving non-conformal couples now write `<time>/fvMesh/polyFaces` (per region in `foamMultiRun`), as OpenFOAM 13 does, so OpenFOAM 13 can post-process and restart from VelaCFD's results.
- OpenFOAM 13/14 `tractionDisplacement` reads `pressure` as a Function1 of time, so restarts from OpenFOAM 13's written fields (`pressure { type uniform; value 0; }`) run instead of being refused, and a time-varying pressure follows its function.
- OpenFOAM 13 and 14 cases with non-conformal couples: the meshWave wall distance now crosses the stitched couple faces, as OpenFOAM's wave does. Cells next to a couple were up to 40% too far from the nearest wall, which changed kOmegaSST's blending functions (ballValve).
- OpenFOAM 13/14 wall distance next to a `nonConformalMappedWall` couple (solid-fluid couples between regions): the faces of the couple did not seed the wall distance, so where they cover the original wall faces the distance came from walls further away (up to 3000 times too large in hotWire), which changed k, omega and nut there. The couple's faces now seed it in OpenFOAM's order, and the wall-face correction fans each wall face about its own centre.
- kOmegaSST and the nut wall functions wrote past an array on meshes with non-conformal couple faces (crash or heap corruption at start-up).
- OpenFOAM 14 atmospheric boundary layer patch types and field functions in a decomposed run now read `atmosphericBoundaryLayerProperties` from the case's own `constant`, as OpenFOAM does. Before, they looked in `processorN/constant` and stopped (turbineSiting).
- OpenFOAM 14 atmospheric boundary layer conditions and field functions in a decomposed case read the case's `constant/atmosphericBoundaryLayerProperties`, as OpenFOAM does.
- OpenFOAM 14 sixDoFRigidBodyMotion and rigidBodyMotion restarts now measure the body's point distances on the mesh of the start time, as OpenFOAM 14 does, instead of on the initial points. A restarted OpenFOAM 14 floating body was up to 2e-3 off in velocity after its first step; it now matches OpenFOAM 14's serial restart to 1e-11, serial and decomposed.
- Coupled patches ignore a `value $internalField;` that expands to an OpenFOAM 14 field function (a dictionary), so OpenFOAM 14 VoF mixers with zonal initial fields start (mixerVesselHorizontal2D matches to 1e-10).
- OpenFOAM 13 and 14 `coupledTemperature`: a wall heat source given as `qs` or `Qs` was ignored without a notice. It is now applied, added before the radiative fluxes in OpenFOAM 13 and after them in OpenFOAM 14, as each version does. Results match OpenFOAM 13 and 14 to 1e-13.
- OpenFOAM 14 `coupledTemperature`: `qrRelaxation` was ignored. The radiative flux is now relaxed against `qrPrevious`, which is read and written so restarts continue the relaxation.
- OpenFOAM 13 and 14 P1 radiation: a restart now reads the written `qr`, as OpenFOAM does. Before, the first restarted step started from zero wall flux, and coupled walls came out about 1e-6 K off OpenFOAM's restart.
- OpenFOAM 14 rigid-body meshes with the refiner (for example
  incompressibleVoF/floatingObject) no longer stop with "topoChange14: wrong
  weights" in decomposed runs: each body's and the exterior's point weights
  are now carried through each mesh change, and every processor takes its
  part of each list. A 2-processor run now equals the serial run.
- OpenFOAM 14 cases: the Lain drag model includes OpenFOAM 14's extra 1.86e-15 Re^5.756 term for 80 <= Re < 1500 (OpenFOAM 13 cases unchanged).
- OpenFOAM 13/14 `fluid` cases with PIMPLE `flow off` now solve only the thermophysics on the fluid at rest, with the radiation fvModel corrected before the energy equation (OpenFOAM 14 concentricCylinders). Before, they stopped on the missing momentum schemes.
- OpenFOAM 13/14 fvDOM grey diffusive walls take the incident flux as the sum of the rays' `qin` as each ray last set it, as OpenFOAM 13/14 do (v1912 sums the rays' current wall intensities). With reflecting walls the radiation intensities were about 1% off.
- OpenFOAM 13/14 cases whose `system/controlDict` ships only as `controlDict.orig` are read from that file, as OpenFOAM 13/14 read a missing file's `.orig`.
- Fluid regions of an OpenFOAM 13/14 `foamMultiRun` case with `flow off` in their PIMPLE dictionary now solve only their thermophysics (no momentum or pressure), as OpenFOAM does (the OF14 vacuumFurnace tutorial).
- OpenFOAM 13/14 `inletOutlet` and `outletInlet` patches with no `value` entry now start as OpenFOAM does: at their `inletValue`, with the constructor's coefficients (value fraction 0, zero gradient) until their first update. Vela previously started them as fixed values, which moved the first step near the outlet (OpenFOAM 14 `wingMotion2D_steady`, whose U, k and omega outlets have no value). Cases from v1912 and v2412 are unchanged.
- OpenFOAM 14 film cases (`isothermalFilm` and `film` regions) now follow OpenFOAM 14's film rules: no buoyant or capillary pressure flux through patches with a fixed velocity, and the film wall delta coefficients `1/(max(delta, 1e-8)/2)`. The OpenFOAM 14 rivuletPanel, rivuletBox, cylinder, cylinderDripping and splashPanel tutorials match OpenFOAM 14 (they were up to 30% off).
- OpenFOAM 14 rhoPorousSimpleFoam cases (the legacy application) run with the application's own energy equation, `fvc::div(phi, Ekp)`, and flux, `interpolate(rho)*flux(HbyA)`, instead of stopping on a missing `div(phi,K)` scheme. The angledDuctExplicit and angledDuctImplicit tutorials match OpenFOAM 14.
- OpenFOAM 14 cases: mesh points are written at max(writePrecision, 15) digits, as OpenFOAM 14 does (they were cut to 15, so at writePrecision 17 some points differed in the last bit).
- potentialFoam on an OpenFOAM 13/14 case whose dynamicMeshDict moves the mesh stitches its non-conformal couples (no cyclicAMI stand-in), and its zero start velocity leaves directionMixed and pressureInletOutletVelocity conditions as written, as OpenFOAM does (compressibleVoF/ballValve). rigidBodyState and sixDoFRigidBodyState accept mesh changes (floatingObject with a refiner).
- potentialFoam stitches the non-conformal couples of a case whose dynamicMeshDict moves the mesh (OpenFOAM 13/14 ballValve), instead of coupling them as cyclicAMI pairs, and keeps pressureInletOutletVelocity and directionMixed values when it zeroes U, as OpenFOAM's `U = Zero` does.
- An OpenFOAM 14 propellerDisk whose `normal` is also used as `$normal` (DTCHullProp's `resistanceDirection $normal;`) no longer stops with "normal: keyword not found".
- `timeVaryingMappedFixedValue` (and the other planar-interpolated inputs) on data that lie nearly on a line, such as the two rows of a 2-D inlet profile: the Delaunay triangulation now treats points within OpenFOAM's tolerances as on a line, so it keeps the same sliver triangles as OpenFOAM and interpolates the same face values (OpenFOAM 14's `pitzDailySteadyExperimentalInlet` was 10% off at the inlet).
- `kOmegaSST` and the `nut` wall functions on meshes with non-conformal couples (OpenFOAM 13/14 `nonConformalMappedWall`) wrote past the end of per-face arrays sized by the poly mesh.
- controlDict `startTime latestTime;` with no `startFrom` (OpenFOAM 14 `vacuumFurnace`) is read as OpenFOAM does: `startFrom` defaults to `latestTime`, and `startTime` is then not read.
- `#calc` with `$<file>!<keyword>` inside an included file (OpenFOAM 14 `moodyChart`'s `#includeFunc Uprofile`) is read relative to the top-level file.
- OpenFOAM 14 `pressureInletOutletVelocity` patches whose `tangentialVelocity` was written as a `nonuniform` list (by decomposePar or a solver write) are read as fixed values instead of being refused as an unknown Function1 type.
- OpenFOAM 14 XiFluid restarts that are already ignited keep the burnt gas as read, as OpenFOAM 14 does, instead of initialising it again from the unburnt gas (T.b was 1e-3 off after one step).
- OpenFOAM 13/14 XiFluid reads the written `rho` at the start time, as isothermalFluid does, instead of the thermo's density (restarts with outer iterations were 4e-3 off).
- OpenFOAM 14 `zonalMixture` solids in decomposed runs: where two materials met on a processor boundary, Vela gave OpenFOAM's serial result instead of what OpenFOAM 14 itself computes in parallel. OpenFOAM 14 takes a processor face's material from its own side. The gate case was 0.16 K off OpenFOAM 14's 2-processor run after 2 s; it now matches to 1e-13. The `of14ZonalSolid` gate compares the decomposed run with OpenFOAM 14's own decomposed result, not its serial one.
- OpenFOAM 13 and 14 solid regions with non-orthogonal correctors now update the solid temperature after each corrector, as OpenFOAM's solid module does. Before this, skewed solid meshes differed from OpenFOAM by up to 1e-5 relative.
- The OpenFOAM run environment's `foamRunTutorials` runs any directory with `system/` as a case, as OpenFOAM's does, and `getApplication` reads `system/controlDict.orig` when `system/controlDict` is missing (OpenFOAM 13 moriyoshiHomogeneous).
- OpenFOAM 13 and 14 `extrudeMesh` from more than one patch logs the patch list in OpenFOAM's long form.
- OpenFOAM 14 `decomposePar` with the multiLevel method indents the per-level "Selecting decomposer" lines, as OpenFOAM 14 does.
- OpenFOAM 14 cases: `setFields` leaves the old `defaultFieldValues` and `regions` entries unread, as OpenFOAM 14 does, and says so in a notice. `topoSet` keeps OpenFOAM 13's deprecation warning and wording. `snappyHexMesh` and `refineMesh` warnings use OpenFOAM 14's "Warning:" head, and distance refinement levels print without a unit. `extrudeMesh` writes its new empty or wedge sides in no patch group.
- Decomposed v2412 overset runs with a limited (TVD) scheme on a vector field, such as `Gauss vanLeer`, now match v2412: the limited field magSqr(U) keeps the processor values computed from U's, as v2412's field functions do, instead of taking the other processor's interpolated values.
- v2412 overset runs with a `leastSquares` gradient or a cell-limited gradient now match v2412: on the overset patch both take zero as the neighbour value (what v2412's overset condition gives), where Vela used the cell value.
- v2412 overset solvers: an acceptor cell takes its donors' explicit convection-scheme correction, the cellCoBlended Courant sums are interpolated at acceptors, Crank-Nicolson's stored terms advance once per time step (as in v2412), moving walls refresh their velocity after each overset move, and the mesh update interpolates U's old-old level and the Crank-Nicolson ddt0(U). linearUpwind, cellCoBlended and Crank-Nicolson rotating-square runs and Crank-Nicolson restarts now match v2412 to round-off.
- Function objects that set a result field from owned-cell values (OpenFOAM 13 `multiply` and the other field expressions, comfort fields) on meshes with cyclic or processor patches wrote past the end of the field when its ghost cells were next filled; channel395 crashed at its first write. A field set that way now gets its ghost slots back.
- `vela decomposePar` and `vela reconstructPar` accept `-noFunctionObjects`, as OpenFOAM's (mixerVesselAMI's Allrun). Gate `reconstructPar2412` case regionsNew.
- `-parallel` runs of serial mesh tools (snappyHexMesh, createBaffles, splitBaffles, splitMeshRegions, refineMesh): level0Edge is kept through the merge and the re-decomposition, taken from the processors when the undecomposed mesh has none and written to every processor again, as OpenFOAM 13's decomposed runs keep it.
- `-parallel` utilities that merge the processor meshes (`refineMesh -parallel` when there is no undecomposed mesh, for example) no longer stop on reconstructParMesh's merge tolerance in ASCII cases with a low writePrecision: the merge is written in binary, and the case's own controlDict is restored before the utility runs.
- `topoSet -parallel` refuses `cellToPoint`, `faceToPoint` and `nbrToCell` (OpenFOAM synchronises them across processors; run per processor they differed silently), and `checkMesh -parallel` no longer crashes on the other processors of OpenFOAM 13/14 cases.
- v2412/v2606 `patchCellsSource` (with `speciesSorption` and `enthalpySorption` walls) put its source on the wrong cells in decomposed runs, so the result was silently wrong (the groundAbsorption tutorial was 4e-6 off in CH4 and 2e-4 K off in T on 2 processors). It now uses the boundary face's own cell. Serial runs were not affected. The sorption gate has a 2-processor case.
- `surfaces` patch surfaces with `interpolate true` interpolate each point in the face triangle that holds it, as OpenFOAM's sampledPatch (decomposed runs too); v2412 and later default to `interpolationScheme cellPoint`; decomposed ensight patch surfaces are written when the master holds none of their faces.
- PBiCGStab on OpenFOAM.com cases (v1912, v2412) with `minIter 1` or more no longer stops at the half step of its first iteration. OpenFOAM.com takes the full step there; only OpenFOAM Foundation counts the iteration first. Stiff equations such as mixtureKEpsilon with dense-suspension drag drifted from OpenFOAM by up to 1e-4 in a few steps.
- v2412 `prghPermeableAlphaTotalPressure` reads `p` as the PatchFunction1 it is (a Function1 of time such as `constant 0`, or a field). Vela's own and v2412's decomposed processor files write it as `constant 0`, which Vela refused, so `damBreakPermeable` failed on 2 ranks; it now matches v2412 (1e-13).
- Planar interpolation (`timeVaryingMappedFixedValue`, turbulent inflow, `externalFileSource`) now builds the same triangulation as OpenFOAM's GEOMPACK routine, with its tolerances for nearly collinear points, and normalises its frame as OpenFOAM does (squared distances in v2412). Samples on regular grids could pick different triangles and give interpolated values about 1e-7 off.
- `vela polyHexcoreMesh`: a rotating-zone surface no longer leaks where another wall (a propeller stem) passes through it at refinement levels finer than the tutorial's; the zone cap is kept in cubes the wall also crosses. Zone faces next to the surface are only joined into the interface where they touch a wall, which removes stray rim faces and keeps cyclicAMI weights near 1 (propeller one level finer: 0.72–1.40, was 0–2.3).
- `vela postProcess` and `-postProcess` runs no longer write an empty `uniform/functionObjects/functionObjectProperties` at each time (OpenFOAM writes it only through runTime.write). Gate `utilities` case postProcess_hartmann.
- A line sample that ends on a wall takes the wall's interpolated value exactly (the cell centre's round-off weight is dropped, as in OpenFOAM), and standalone `postProcess` no longer writes `uniform/functionObjects` into the start time.
- The ESI `profiling` sub-dictionary of system/controlDict, which only reports timings, no longer counts as an unread setting under `-strict`.
- `reconstructPar -allRegions -newTimes` (v1912 and v2412 cases, the reverseBurner tutorial's Allrun): every region reconstructs the times the case did not have before the run, as OpenFOAM does. For v2412 the reconstructed files now match v2412's exactly: list entries whose values are all the same are written `uniform` (Field::writeEntry), and generic (libthermoTools) patch fields write their value last.
- OpenFOAM v1912 and v2412 cases read an ASCII number within 1e-300 of zero as 0 (OpenFOAM's ScalarRead); OpenFOAM 13 cases keep it.
- `reconstructPar` in v2412 and later cases reconstructs clouds in v2412's order (its hash table of cloud names), not in directory order: the log no longer depends on the file system.
- `vela reconstructPar` accepts `-noLagrangian` on OpenFOAM.com cases and v2412's `-no-lagrangian` (the dsmcFoam tutorials' Allrun uses it), with OpenFOAM's log line.
- `redistributePar -parallel` no longer hangs when the reading code makes a collective call: the master works as a serial run while the other processes wait. Plain (not decomposedBlockData) files in a collated `processors<N>/` directory are read as one file every processor shares, as v2412 does (v2412's iglooWithFridges Allrun writes its fields there).
- `vela redistributePar` on OpenFOAM v2412 cases no longer refuses libthermoTools patch conditions such as `compressible::turbulentTemperatureRadCoupledMixed`: it writes them generically, as v2412's redistributePar does (the last step of the snappyMultiRegionHeater tutorials).
- `refineMesh -parallel` now writes the same processor meshes as OpenFOAM's own decomposed run, face for face and point for point (v2412, OpenFOAM 13 and 14), when every processor face has its cells refined on both sides or on neither. Each processor mesh is refined on its own, and its processor faces are ordered and turned as each version does. Selections that refine only one side of a processor face still run on the merged mesh, with a notice that the numbering can differ. Sets that the run does not change are left untouched on the processors.
- OpenFOAM 13/14 `refineMesh -parallel` writes the processor meshes' owner/neighbour note in the compact form of a topology change, and OpenFOAM 14 puts its processor patches in the `processor` group, as OpenFOAM's decomposed refineMesh writes them.
- `refineMesh -parallel` now numbers the processor meshes like OpenFOAM when only one processor refines the cells next to a processor boundary: the other processor's faces are split to match (v2412, OpenFOAM 13 and 14).
- `refineMesh -parallel` writes what OpenFOAM's decomposed refineMesh writes: each processor's own cellMap and empty zone files (v2412), the processors' old addressing files kept (v1912/v2412) or removed (OpenFOAM 13/14), and the undecomposed mesh left unchanged. Its log shows OpenFOAM's sums over the processors, and meshes written to a time directory carry that time in their headers.
- Refining runs (v1912 and v2412 cases) write the whole mesh, empty zone files and the hexRef8 data at every write time once the topology has changed, as OpenFOAM does, with OpenFOAM's list forms and its compacted `refinementHistory` (children in hexRef8's anchor order; a processor's history is its clone of the whole mesh's).
- v2412 interFoam writes `alpha.<phase>_0` (the step's starting alpha) once alpha has sub-cycled, as v2412 does.
- `sets` function object: face/midPoint sets no longer hang decomposed runs where only some processors hold sample points.
- OpenFOAM 13/14 foamMultiRun cases with moving non-conformal couples between regions (`nonConformalMappedWall`) run on several processors: a processor whose part of the couple had no faces at the start and gained them with the move kept wall distances for its old faces only, so its wall functions read past their end. The fluid's velocity was wrong by up to 0.14 in `notchedRoller` on 4 processors from the second step, and differed from run to run. Serial runs were not affected. (Affected 0.12 pre-releases since PR 628.)
- Restarts of multi-region cases with `directionalPressureGradientExplicitSource` or `meanVelocityForce` in a region now start from the initial gradient, as OpenFOAM does: OpenFOAM writes the gradient under `<time>/<region>/uniform` but reads it back from `<time>/uniform`. Vela read the saved gradient, so the restarted flow drifted without a warning (windshieldCondensation restart: cabin velocity 27% off).
- OpenFOAM 13 `splitMeshRegions` region meshes carry OpenFOAM 13's compact owner/neighbour note; `-parallel` utilities working on the undecomposed mesh keep only the extra mesh files (`pointLevel`, sets, ...) that the processors have too.
- v2412 `renumberMesh -parallel` writing a new time renumbers the processors' decomposition maps where they were read (`constant/polyMesh`), as v2412 does, instead of writing copies into the new time's `polyMesh`.
- Decomposed restarts no longer write past the end of fields read from the restart time: the mixture density of `interCondensatingEvaporatingFoam` (which crashed), `rDeltaT` of local time stepping, `dpdt` on moving meshes and a few re-read fields now keep the room for the processor-neighbour cells.
- DPMFoam/MPPICFoam with outer correctors and relaxation now match OpenFOAM again: the pressure field relaxation is applied, the velocity is rebuilt from the relaxed pressure, and the momentum relaxation includes the cloud's implicit drag. This fix was listed in an earlier changelog but its code never reached a release; MPPIC column with 3 outer correctors and relaxation 0.7 had a carrier velocity 100% off.
- `Gauss pointLinear` gradients on moving meshes rebuild their point weights when the points move, as listed in an earlier changelog whose code never reached a release (movingCone was 1e-4 off in U).
- `rhoPimpleAdiabaticFoam` restarts now continue as OpenFOAM's do: `T_0` sets the old levels of the compressibility and `phiByRho_0` is the old flux in `ddtCorr`, both read at a restart and written at write times. Before, a backward-ddt restart was up to 3e-4 off OpenFOAM's restart.
- GPU builds of rhoCentralFoam and rhoCentralDyMFoam no longer turn part of an `inletOutlet` or `pressureInletOutletVelocity` outlet into an inlet when the outlet's initial velocity is zero. The face mass flux there is now exactly zero, as on the CPU and in OpenFOAM, instead of a 1e-19 rounding residue whose sign read as inflow. With `value uniform (0 0 0)` on such an outlet, the GPU result was up to 25% off in pressure after three steps.
- OpenFOAM 13/14 `rigidBodyState` and `rigidBodyForces` now write their start-time row, as OpenFOAM does: the rigid body is built when a function object first asks for it.
- Utilities that rewrite fields (decomposePar, renumberMesh, transformPoints, ...) evaluate a `rotatingWallVelocity` patch without a `value`, as its constructor does (the wall velocity less its normal component), instead of refusing it (mixerVesselAMI). Gate `decomposePar2412` case ami.
- `runTimeControl` average condition with OpenFOAM v2412 or later case files: averages, log report and the state written to functionObjectProperties follow v2412 (means shared by a control's conditions, single-counted approximate window), a restart carries the state on instead of being refused, and after setting its trigger the control resets and runs again from the next step as v2412 does.
- The scalarTransport function object with a `phase` no longer corrupts memory in decomposed runs: it scaled its source matrix over the field's ghost cells too, which crashed interFoam angledDuct on 2 processors.
- `setFields -parallel` writes the processor patch values as OpenFOAM does (OpenFOAM 13/14 the cells beside them, v2412 the neighbouring processor's cells) and logs the totals over all processors.
- `sets` with `interpolationScheme cellPointFace` (OpenFOAM v1912 and v2412) now interpolate as OpenFOAM does on uniform and cloud sets, instead of taking the cell value. This fixes v2412 simpleCar's sampled pressure, which was 6e-4 off and now matches to 2e-14. Other set types still use cellPoint and say so in a notice.
- `sets` function objects with `interpolationScheme cellPointFace` no longer stop a `dynamicRefineFvMesh` run: after a mesh change they take the value of the cell holding each sample point, with a notice.
- `sets` function objects sample symmetric-tensor fields made by other function objects (`turbulenceFields` R/devReff), in their own raw file per set as OpenFOAM, with cell, cellPoint (OpenFOAM's symmetry/wedge point constraints on tensors) and cellPointFace interpolation (backwardFacingStep2D).
- `interpolationScheme cellPointFace` on face, midPoint and midPointAndFace sets uses the face each sample lies on, as OpenFOAM (it fell back to cellPoint).
- `probes`/`patchProbes` open the file of every field that exists at the start under the start time with its header, as OpenFOAM v1912/v2412, even when no row is written (timeStart after the run, vortexShed); with an empty `probeLocations` nothing more is written.
- Overset meshes (v2412 forms): the explicit correction of `linearUpwind`, `LUST` and blended convection schemes is now interpolated at the interpolated cells, as v2412 does. `leastSquares` gradients and `cellLimited`/`cellMDLimited` limiters now take zero as the neighbour value on overset faces, as v2412 does. Before these fixes, cases using them differed from v2412 by up to 1e-3.
- `Gauss pointLinear` gradients on moving meshes now rebuild their point weights when the points move. They had kept the starting geometry, about 1e-3 off.
- DPMFoam/MPPICFoam: pressure relaxation (`relaxationFactors { fields { p ...; } }`) is now applied, and the velocity correction uses the relaxed pressure. Momentum relaxation now includes the cloud's implicit drag in the diagonal, as OpenFOAM does. Before, relaxed cases differed by up to 3e-5.
- interFoam with Crank-Nicolson on decomposed meshes: `ddt0(rho,U)` now uses the density from two steps back. It had used the previous step's density (on decomposed meshes only), which put U up to 2 m/s off from the third step on.
- Decomposed moving-mesh runs with `backward` (or Crank-Nicolson) wrote `V0` including the ghost cells, so `reconstructPar` refused the time. `V0` now holds only the processor's own cells.
- `PBiCG` on decomposed meshes, and on meshes with cyclic patches, used to switch silently to `PBiCGStab`. It is now real PBiCG: the transposed products cross the interfaces using the neighbour row's coefficient, as OpenFOAM does. With loose tolerances this had given different results (cavity on 4 processors: U 2e-5 off; now 1e-15).
- OpenFOAM 14 single-region `solidDisplacement` (foamRun) now repeats the D solve while its initial residual is above the PIMPLE `D` tolerance, up to `nCorrectors` times, as OpenFOAM 14 does. It used to solve once (OpenFOAM 13's form), which was 17% off with `nCorrectors 3`.
- The `faceLimited`, `faceMDLimited`, `fourth` and `Gauss skewCorrected` gradients, and `skewCorrected` interpolation, now run on decomposed meshes and meshes with cyclic patches. They used to be refused. Coupled faces use the neighbour's values and gradients, as OpenFOAM's coupled patches do, and the skewness test is taken over all processors. On the elbow's skewed mesh over 2 processors, they match OpenFOAM `-parallel` to 1e-11.
- `decomposePar` and `reconstructPar` now handle the particle collision records (`labelFieldField`, `vectorFieldField` cloud fields) in OpenFOAM v2412's forms. They used to be refused, which stopped decomposed DPM/collision runs (hopper) at reconstruction.
- The `Gauss pointLinear` and `pointCellsLeastSquares` gradients now run on decomposed meshes; they used to be refused. Point values are summed over every processor sharing the point. `pointCellsLeastSquares` collects the cells and boundary faces of every processor that touches one of the cell's points. Like OpenFOAM, `pointLinear` puts no correction on processor faces, so its results depend on the decomposition. On the elbow over 2 and 4 processors, both match OpenFOAM `-parallel` to 1e-12.
- Point interpolation on decomposed moving meshes now joins the processors' copies of a shared point even when their coordinates differ by round-off. That happens with motion solvers such as `velocityComponentLaplacian`, where each processor moves its own copy. The copies used to be treated as separate points, so the point values were wrong there: decomposed `movingCone` with `pointLinear` was 6e-2 off in U and now matches OpenFOAM `-parallel` to 1e-8. It affected `pointLinear` and the interface reconstruction of `interIsoFoam` on such meshes.
- Restarts of the laminar `Maxwell` model now read and write the polymer stress's old time (`sigma_0`) and, with Crank-Nicolson, its scheme state (`ddt0(sigma)`), as OpenFOAM does. Before, the restart used `sigma` as its own old time: planarContraction restarted 8e-2 off in sigma, and now matches to 1e-15.
- `freestreamPressure` now starts as zero gradient (valueFraction 0) until its first update, as in every OpenFOAM release. Before, it started as fixed value for ESI cases. That made no difference from a uniform start, but on a restart SIMPLEC's first `snGrad(p)` was wrong: airFoil2D with SIMPLEC restarted 4e-3 off, and now matches to 1e-13.
- Overset restarts read the start time's `cellTypes` as the stencil's old-time cell types, as OpenFOAM does: before, the first hole cut after a restart treated every cell as previously calculated, so cells that had been holes came back differently (v2412 rotatingSquare restarts were 74% off; now 1e-14).
- OpenFOAM 13/14 `shockFluid`: the viscous momentum and energy solves now use the `<field>Final` solver controls on the last outer corrector, start from the fields at the start of the corrector, and relax against those fields, as OpenFOAM does. With the tutorials' tolerance-limited `smoothSolver` this put `shockFluid/movingCone` 3e-8 off after the first step; it now matches to 1e-13 up to its first mesh swap.
- OpenFOAM 13/14 shockFluid with the meshToMesh topology changer: the solver rebuilt on the next mesh keeps the step's time step instead of sizing it again from the mapped fluxes. OpenFOAM 14's shockFluid/movingCone tutorial now matches to 1e-9 past both swaps (was 7e-5).
- Written field files now put short lists (up to ten entries) of vectors and tensors on one line for v1912 cases too, as OpenFOAM v1912 does (`nonuniform List<vector> 3((a b c) ...)`). Before, only scalar lists were.
- Cloud files follow OpenFOAM's list layout in every version. Fields of up to one entry, or up to ten entries of a plain type, go on one line (`1((0 0.25 0))`). `N{v}` and one-line lists are followed by a single blank line before the closing divider. `positions` and `coordinates` start right after the header's blank line. This covers kinematic, DSMC, molecular-dynamics and laser clouds, and `mapFieldsPar`.
- `sixDoFRigidBodyMotion` with the symplectic solver took the body weight's moment after the solve had moved the body; every OpenFOAM version takes it at the state the solve starts from. Bodies whose centre of rotation is not the centre of mass (wingMotion) now match OpenFOAM's torque to 1e-12 instead of 1e-8.
- `snappyHexMesh` reads the decomposition entries of a `distributedTriSurfaceMesh` geometry (`numberOfSubdomains`, `method`, `n`, `decomposeUsingBbs`, ...) instead of refusing them; a serial run queries the surface as a `triSurfaceMesh`, as OpenFOAM does (v2606's distributedTriSurfaceMesh tutorial runs with only Vela).
- `vela snappyHexMesh` follows fvSchemes `geometry { type highAspectRatio; }` (OpenFOAM v2006 and later) in every mesh-quality check of the castellation, snap and layer stages, as OpenFOAM's fvMesh does; it was refused. airfoilWithLayers and block_with_curvature now run whole with only Vela and match OpenFOAM v2606.
- `snappyHexMesh -parallel` per processor now meshes the OpenFOAM v2412 tutorials it ran into trouble on: refinement with `nCellsBetweenLevels` above 2 (insidePoints) runs across the processors, curvature refinement compares the surface normals across processor faces, straight-edge and merged-face undo steps restore points and faces across processor boundaries (injectorPipe), removing unreachable regions no longer hangs when one processor has nothing to remove (motorBike), layer extrusion that stops at a processor boundary no longer fails, the final mesh check counts the processor faces as OpenFOAM does, and layer fields write OpenFOAM's form of a patch with no faces on a processor.
- `snappyHexMesh -parallel` now meshes per processor with `nSmoothInternal`, face splitting (`nFaceSplitInterval`), overset patches and a `refinementHistory` decomposition constraint (rigidBodyHull overset-1 and overset-2, interFoam motorBike), where it used to mesh serially and decompose again.
- `snappyHexMesh -parallel` per processor on OpenFOAM v2606 cases combines the processor copies of the displacement as v2606 does (the patch values set after the other patches' conditions and combined by smallest magnitude, the scaled displacement by largest vector), so snapped and layered meshes match v2606 to the last digit (turbineSiting), including the layer mover's step after the slip patches (createZeroDirectory and adjoint motorBike).
- `snappyHexMesh -parallel` per processor prints the number of repatched faces summed over the processors.
- `snappyHexMesh` on OpenFOAM v2006 and later cases snaps to `searchableSphere` surfaces with those versions' arithmetic for the nearest point, so snapped points no longer differ from OpenFOAM in the last digit.
- snappyHexMesh: "Mesh refined in", "Mesh snapped in" and "Layers added in" give the whole stage's time (writing included) and "Wrote mesh in" the write alone, as OpenFOAM's stage timers; they printed about 1e-05 s.
- `vela snappyHexMesh` on OpenFOAM v2606 cases: the layer shrinker's inverseDistance diffusivity takes the cells' wall distances on every patch (v2606 made the distance zeroGradient), v2606's warning about a surface's `regions` keys that match no region is printed, and the shrinker's solver lines are written at the controlDict writePrecision (all versions). iglooWithFridgesDirectionalRefinement's serial mesh and log are identical to v2606's.
- `snappyHexMesh` in OpenFOAM v2606 cases now writes the leak-path files the way v2606 does. `unnamedClosureFaces.vtp` gives the right connectivity byte count (v2412 gives four times too many), and the leak-path geometry names OpenFOAM 2606 as its writer. A location in no cell is retried slightly moved, and the "not reachable" and "Did not manage to close gap" warnings appear when v2606 prints them.
- `snappyHexMesh` and `refineMesh` write the `--> FOAM Warning :` header of their warnings to standard output, next to the message, as OpenFOAM does (it went to standard error, so a combined log showed it out of place).
- Decomposed runs with kOmegaSST and `omegaWallFunction` (v1912, OpenFOAM 13
  and 14 cases) stopped with an MPI error when a processor had no wall faces
  next to one that had some.
- Surface function objects (patchSurface, isoSurface and other `surfaces`) now run on OpenFOAM 13/14 cases whose mesh is refined while it moves (rotatingCube): they are cut again after each mesh change and after the step's motion, as OpenFOAM does, instead of being refused. OpenFOAM 14 `functionalFixedValue` conditions also read back after a refinement.
- `thermoCoupleProbes` keeps its bead temperatures in the shared functionObjectProperties dictionary instead of rewriting the file, so the state of other function objects written at the same time is no longer lost.
- `topoSet -parallel` reports set sizes and face counts summed over the processors, as OpenFOAM's decomposed topoSet does, instead of processor 0's.
- OpenFOAM 13 `topoSet` prints OpenFOAM 13's deprecation warning, `Reading "<dict>"` and its source wording (sphere, cylinder, rotated box, neighbour count, patch, set and zone sources); `setToFaceZone` reads `set`.
- OpenFOAM 13 `setFields` logs its `-dict`, warns as OpenFOAM 13 does when face values of the deprecated entries fall on internal faces, and skips empty patches; v2412 `setFields`/`topoSet` log the `-dict` file name.
- `mapFields` prints the source root absolute in every dialect, OpenFOAM 13's header and time lines, and maps fields in OpenFOAM's per-type order.
- OpenFOAM 13 decomposed `sets` function objects sample on the master like OpenFOAM 13 (processor faces take the value across the face) instead of refusing.
- OpenFOAM 13 `checkMesh` prints OpenFOAM 13's checks: no zone or boundary-openness checks, patch bounding boxes under "Checking geometry", the full cell determinant, and no sets (OpenFOAM 13 writes them only with `-writeSets`); v2412 shows an empty cellZone's bounding box as v2412 does.
- OpenFOAM 13 `renumberMesh` leaves `p.orig` alone when `p` is there (and reads a lone `p.orig` as `p`); OpenFOAM 13 `createBaffles` keeps `polyMesh/sets`; OpenFOAM 13 `mergeMeshes -addCases` logs the case path as given; OpenFOAM 13 `foamDictionary` prints `New entry ...` for `-set` and nothing for `-add`.
- v2412 `foamToVTK` logs the memory lines and `Including fields`, and writes 9 items per ascii line.
- v1912 interFoam, overInterDyMFoam, compressibleInterFoam and MPPICInterFoam cases: the alpha flux limiter now takes its gradient as OpenFOAM v1912 does, from the blend `cnCoeff*alpha1 + (1 - cnCoeff)*alpha1.oldTime()` (also under Euler), with calculated patches and the default gradient scheme. Before, a limited `grad(alpha.water)` entry was applied there (damBreak: U 20% off v1912 after 3 steps), and a limited default scheme used alpha's own patches (0.2% off). Vela had used v2412's form for both.
- `refineMesh -parallel` (on the merged case, re-decomposed by parent
  cell) and refineMesh on meshes with cyclicAMI patches; `-debug-switch
  GAMGAgglomeration` is accepted with a notice; coded functions can call
  `sleep()`; finite-area solvers read `system/finite-area/faSchemes` and
  `faSolution` in v2412 cases. The v2412 implicitAMI-nonblocking tutorial
  now runs its whole Allrun.
- `redistributePar -reconstruct` over root times that already exist, with
  each processor's `uniform/` linked to the root's (the v2412
  mesh/parallel/filter Allrun now runs with only Vela); collated
  `decomposePar` writes a processor's missing cloud field as v2412 does
  (`0()`), and the reconstructParClouds2412 gate checks its
  redistribute, collated and control cases again.
- OpenFOAM v2412 cyclicAMI weights on curved non-conformal patches (faces overlapping more than their area) are now computed as v2412 does, bit for bit: vectors divided by scalars component by component, every intersection piece added to the running area, weights a/sum(a) and the covered fraction sum(a)/(the AMI's face area). The refusal of such couples in setFields, createPatch and checkMesh logs is lifted (mixerVesselAMI's setFields, the propeller meshes); setFields prints the AMI log at writePrecision. Gate `setFields2412` case curved.
- OpenFOAM v2412 cases: `areaWrite` writes v2412's ensight layout: the area mesh is `region0` (`areaWrite/region0/region0.case`), files are binary unless `formatOptions` say otherwise, `fieldsDict` is v2412's writer state file, and there are no `centres` or `faceAreaNormals` fields. The v2412 planeTransport tutorial's areaWrite output now matches.
- OpenFOAM v2412 cases: `ensightWrite` writes binary files unless its `format` entry says otherwise (v1912 follows the case's `writeFormat`).
- `vela decomposePar` with `libs (atmosphericModels)` on v2412 cases writes `atmNutkWallFunction` in v2412's form instead of refusing it, and the v2412 `atmBoundaryLayerInlet*` conditions write `initABL 0` after the first write, as v2412 does.
- v2412 cases: `Lambda2` now writes v2412's sign (the middle eigenvalue of the symmetric part, positive), where Vela wrote the negative v1912 value.
- v2412 cases: `limitFields` writes the limited fields at its own write times, and `solverInfo` writes a table row at every execution, as v2412 does.
- `multiply` with a `<field>_0` operand and `div` of a volume field now write the right dimensions.
- OpenFOAM v2412 `interCondensatingEvaporatingFoam` corrects the interface once per outer iteration (after the alpha sub-cycles), not after every alpha corrector; cases with flow differed from v2412 at 1e-3.
- OpenFOAM v2412 `interCondensatingEvaporatingFoam` now makes the flux it reads divergence free once at the start of a run (v2412's `initCorrectPhi.H`), as v2412 does. Before, a restarted run kept the phase-change divergence in the flux and drifted from v2412: on a restarted condensatingVessel U was 50% off after one step, and now matches to 5e-10. v1912 cases are unchanged.
- v2412 `createPatch` no longer logs the creation of cyclicAMI interpolations when the start time has no fields (v2412 builds them lazily); cyclicACMI ones are still logged.
- `vela decomposePar` on OpenFOAM v2412 cases now accepts a `uniformFixedValue` whose `uniformValue` is an `expression` (with `variables` and `functions`, as in the squareBendLiq tutorial). It writes the dictionary token by token and maps the `value`, as v2412 does. It used to refuse the case.
- `vela decomposePar` on v2412 overset cases matches v2412: a `pointMesh/boundary` of the mesh's own patches is read and no processor copy is written (it refused before), `-cellDist` writes the overset patch's value, and an overset patch field keeps a value it is given (v1912's overset fields still take the cells' values).
- v2412 cloud on a region surface film (reactingParcelFoam, `thermoSurfaceFilm` with `splashBai`): a parcel absorbed through a dry or wet splash now gives the film no energy, as v2412's KinematicSurfaceFilm does (Vela gave it mass*hs, as v1912 did). Silent: on a coarse hotBoxes the film was 1.9 K warmer where parcels landed and the vapour 13% off. Splash parcels on region films now also use v2412's dMinSplash/dMaxSplash and its velocity sum.
- Decomposed films: the cloud log's film counters are summed over the processors (each process printed its own), and v2412 region films print "mass absorbed" and store massTransferred, as v2412 does.
- Decomposed curvatureSeparation (film injection) no longer reads past its arrays at processor faces (heap overrun).
- Decomposed surface films (v1912 and v2412): the film's pressure gradient on a processor face now uses the processor values OpenFOAM has there, which lag one step for the mapped gas pressure and the impingement pressure (OpenFOAM sends them before the mapped patch pushes the new values). A decomposed evaporating film was 3e-4 off OpenFOAM's decomposed run in the film velocity; it now matches it to 6e-10 (it followed OpenFOAM's serial run before).
- Decomposed v2412 finite-area films (velocityFilmShell): the film's velocity solve coupled processor edges with v1912's sign, but v2412's interfaces subtract the neighbour's values. Film flowing across a processor edge was 3e-5 off OpenFOAM's decomposed run, and that error grew. It now matches to 1e-14.
- Decomposed finite-area films: a processor holding none of the film (or none of its processor edges) ran the area solves with the serial solver, and limitHeight's correction on one processor only, so the run aborted with an MPI message mismatch. A processor with no film faces no longer refuses a cloud-film case.
- v2412 decomposed overset runs (overPimpleDyMFoam, overSimpleFoam) now follow v2412's own decomposed run instead of its serial one: processor values of rAU, HbyA and the viscous stress come from before the acceptor passes, U and p keep their processor values from the solve through the hole copy and the next mesh update, and the segregated vector solve adds stale processor values as a source, as v2412 does. rotatingSquare on 2 processors matches v2412's 2-processor run to 1e-12 (was 7e-2).
- v2412 decomposed runs: a face sample set keeps both processors' samples at a processor face, surface points shared by processors are merged, and `cuttingPlane` and `isoSurface` (topo) are no longer refused.
- v2412 vtp surfaces carry the connectivity byte count and the 9-values-per-line ascii layout that v2412 writes.
- A surface with no faces on any processor is not written in decomposed runs either (OpenFOAM 13 isoSurface at the start time).
- forces `writeFields` in decomposed runs (each processor writes its fields), and in v2412 cases the fields are named `force` and `moment` (`<object>:force` only with `useNamePrefix`), as v2412 writes them.
- v2412 interIsoFoam cases with `porosityEnabled true` and no `JensenEtAl2014Coeffs` run again when the flow is frozen (`frozenFlow yes`), as in OpenFOAM v2412, which reads the coefficients only with the momentum equation (the discInConstantPorousFlow tutorial).
- `vela decomposePar` and `vela renumberMesh` (also `-parallel`) now write
  `lumpedPointDisplacement` point patches as OpenFOAM v2412 does (controllers,
  `dataWritten` on the owner patch, the externalFileCoupler log lines), and
  `renumberMesh` keeps point fields' processor patches. The v2412
  `lumpedPointMotion/building/steady` tutorial's `Allrun.pre` runs with only Vela.
- OpenFOAM v2412 `MPPICDyMFoam`/`DPMDyMFoam` on a moving mesh now match v2412: `correctPhi no` is supported (the carrier flux is `Sf & Ucf` made relative), injected parcels are located in the moved geometry, and a parcel's step fraction advances in v2412's multiplication order (one parcel of the `column` tutorial otherwise took an extra sub-step).
- v2412 and later: MPPICDyMFoam accepts an MPPIC packing model on a moving mesh, as OpenFOAM does (only damping models stop). An injection position outside the moved mesh now leaves the parcel on the wall face, where v1912 rules stop the run.
- Decomposed runs with v2412's phase-permeable wall conditions
  (damBreakPermeable): prghPermeableAlphaTotalPressure reads p as the
  PatchFunction1 it is ("constant 0", as decomposePar writes it), and both
  conditions accept the mixed coefficients decomposePar writes (unread, as
  in v2412) under -strict. Gate `permeableV2412` decomposed case.
- A `readFields` function object naming a field the solver already holds (such as `phi`, in the v2412 rhoSimpleFoam aerofoilNACA0012 tutorial) no longer stops the run; the field stays as it is, as in OpenFOAM.
- Cases run without an OpenFOAM installation in the v2412 dialect read v2412's own `caseDicts/setConstraintTypes`: cyclicAMI patches take the internal field as their value (decomposePar no longer refuses them, as in interPhaseChangeDyMFoam's propeller) and processor patches carry none. Gate `decomposePar2412` case ami.
- OpenFOAM v2412 cases: `sets` store their average/min/max/size results (per set and over all sets) and write one raw file per set with all its fields; `valueAverage` writes `regionFunctionObject.dat` (as v2412 does), logs the delta and stores `<field>Mean`; `reference` reads `refValue` as v2412's Function1 (`sample`, `functionObjectValue` or a constant) and logs "Reference value:". v2412 simpleCar's valueAverage and reference outputs now match.
- v2412 and later solarLoad: a faceZone with its own entry in `constant/boundaryRadiationProperties` now shades the sun's direct beam when it is opaque, as in OpenFOAM. VelaCFD ignored such entries without saying so: the walls under an opaque internal plate got full sunlight. Zone faces themselves take no solar flux, as in OpenFOAM. Shading zones combined with `useReflectedRays`, and zone faces on transparent patches, are refused by name.
- OpenFOAM v1912/v2412 cases now write `uniform/time` in OpenFOAM's form
  (the value at 18 digits, the steps at the write precision, a blank line
  after each entry), write the empty `uniform/functionObjects/functionObjectProperties`
  at every write time when no function object stores anything, and leave
  the patch interaction block out of a cloud's OutputProperties when its
  model is `none`, as OpenFOAM does.
- `vela redistributePar -reconstruct` on a v2412 case joins clouds as v2412
  does: parcels located again in the whole mesh, coordinates and positions
  of class `Cloud<passivePositionParticle>`, empty clouds left out. The
  v2412 IO/fileHandler tutorial's reconstruction is now identical to
  v2412's apart from the held `oriented` flux line.
- OpenFOAM v2412 and later cases write the `UCorrect` cloud field for every kinematic cloud (zero outside MPPIC), as v2412's KinematicParcel does; before, only MPPIC clouds had it (hopperEmptying's cloud files now match v2412's).
- `vela viewFactorsGen` now follows OpenFOAM v2412 and v2606 when a case has no
  `finalAgglom` (their tutorials no longer run `faceAgglomerate`). Each wall face
  is its own radiating surface, rays are blocked as v2412's ray test blocks them,
  near faces use the v2412 Gauss quadrature, and F, globalFaceFaces and mapDist
  come out in each version's layout. Before, it stopped with "cannot find file
  constant/<region>/finalAgglom". externalSolarLoad and multiRegionHeaterRadiation
  now give the same files as OpenFOAM, byte for byte.
- viewFactor radiation in v2412 and later cases now solves each band on its own
  and sums the bands' fluxes, and leaves out the self view factor, as v2412 does.
  In v2606 cases the direct sunlight (qprimaryRad) is also subtracted, as v2606
  does. Two-band cases such as externalSolarLoad had wall qr up to 230 W/m2 off;
  they now match to 1e-12.
- topoSet on OpenFOAM v2412 and later cases writes a cellZoneSet, faceZoneSet or pointZoneSet set file in OpenFOAM's hash-table order (it was sorted), and v2606 cases get v2606's zones file layout.
- refineMesh on OpenFOAM v2412 and later cases orders the halves of split faces as OpenFOAM does when a cell's loop crosses faces far apart in numbering (one face pair could come out swapped).
- `localAMIComm` in a v2606 controlDict's OptimisationSwitches is accepted (it only decides which ranks take part in AMI exchanges).
- OpenFOAM v2606 cases of kinematicParcelFoam now divide the parcels' momentum source by `rhoInf`, as v2606 does. Vela used v2412's form, which leaves the source `rhoInf` times larger, without a notice. In v2606's pitzDailyWithSprinklers the film was 30% off after 200 steps, and the gas U 19% off in a small coupled case.
- OpenFOAM v2606 `coneNozzleInjection` with `injectionMethod disc` places parcels at the radius fraction `sqrt(rnd)`, and its speed is read as `Umag` (`UMag` still works). Vela drew v2412's `rnd` in v2606 cases too, which affects v2606's aachenBomb.
- `valueAverage` with OpenFOAM v2412 or later case files: a restart carries on the averaging from the start time's functionObjectProperties as v2412 does (unless `resetOnRestart`), and that file is written in v2412's layout.
- `valueAverage` now continues its averages across a restart as OpenFOAM v2412 does (each field's total time, an exact window's stored values and the means are read from and written to `uniform/functionObjects/functionObjectProperties`, also inside `multiFieldValue`). Before, a restarted run started every average again, up to 40% off. v1912 cases keep v1912's behaviour (the averages start again), and v1912 results are stored under `results`.
- `valueAverage` vector means now pass through text at the write precision every step, as in OpenFOAM (they drifted by about 5e-7).
- `vela viewFactorsGen` (OpenFOAM v2412 and v2606 forms): a ray passing exactly through a wall's edge is now blocked or not as in OpenFOAM, whose answer depends on how its search tree groups the wall triangles. Vela builds the same tree. Before, such rays could count as visible where OpenFOAM blocks them (seen on 2 of about 40,000 rays in a decomposed room with a pillar).
- `vela viewFactorsGen` without `-region` wrote `location "constant/";` in the headers of its files instead of `"constant"`.
- VTK XML binary files of OpenFOAM v2606 cases break the line after a
  base64 block only when the block ends with padding, as v2606 writes them
  (v1912 and v2412: always).
- Moving meshes (v1912 and v2412 cases): the wall distance now follows OpenFOAM's one-per-mesh `wallDist`. An `inverseDistance` motion diffusivity creates it before the turbulence model, so the turbulence model uses the distance to the diffusivity's patches, and `updateInterval` in the fvSchemes `patchDist` (or, without such a diffusivity, `wallDist`) dictionary recomputes it only every N time steps. Vela used to compute both distances every step and ignored `updateInterval` without a notice.
- Wave forcing, wave fractions and wave velocities on moving meshes cut the cells with the tet decomposition the mesh had when it was first needed, kept while the points move, as OpenFOAM does (polyMesh::tetBasePtIs). Before, the decomposition came from the moved mesh, which put OpenFOAM 14's floatingObjectWaves 2.4e-5 off in U after one step; it now matches to 3e-11.
- Moving meshes with wedge patches keep the wedge transforms of the mesh as
  built while the points move, as OpenFOAM does (it works them out only when
  the mesh is built). OpenFOAM 14's incompressibleFluid movingCone moves its
  wedge points by about 1e-11 m, which changed p by 1e-7; it now matches
  OpenFOAM 14 to 2e-12 (gate `of14MovingCone`).

### Performance

- Matrix colourings build their position arrays only for the solvers that work on colour-ordered vectors, so GAMG levels and other coloured matrices no longer hold them (about 5% of solver memory on motorBike). Results are unchanged.
- CPU builds on Linux keep freed memory in the heap for reuse (glibc: blocks up to 32 MB come from the heap, up to 1 GB of freed memory is kept). Each temporary field used to be mapped fresh from the system and fault in its pages on first touch; a 480k-cell reacting Euler bubble column runs about 20% faster on 4 threads for about 2% more peak memory. Results are unchanged. `VELA_MALLOC_TUNE=0` turns it off, and user-set `MALLOC_MMAP_THRESHOLD_`/`MALLOC_TRIM_THRESHOLD_` are respected.
- Starting hex refinement on an existing refined mesh (`snappyHexMesh -parallel` after each load balance, `refineMesh`, `dynamicRefineFvMesh` restarts) is faster: the cell corner search keeps flat lists, and the face users found by the rebuild check are kept for the next refinement.
- interIsoFoam on static meshes (also decomposed and with plain cyclic patches) runs the isoAdvector step on the device: point values, upwind volumes, the surface-cell search, the divergence, the update and the bounds are kernels, and only the surface cells are cut on the host (the conservative bounding runs there on the cells around them). Results are the same as the host version, bit for bit. At 2M cells on 4 CPU threads the step takes 0.07 s instead of 0.65 s; on a GPU it no longer copies the whole alpha, U and phi fields to the host every step. `VELA_ISO_HOST=1` keeps the host version.
- interIsoFoam on moving meshes: the point interpolation keeps its sources across a mesh move and renews only its weights and constraints, on several host threads. Results are unchanged; at 1M cells the per-step mesh-motion cost drops from 2.5 s to 1.0 s on 4 threads.
- In-order cloud moves on GPU builds (`cellValueSourceCorrection`, stochastic dispersion, `splashBai`, steady clouds) can copy only the memory they touch. Set `VELA_HOST_SCOPE_LAZY=1` (Linux) to opt in. Large arrays are then fetched in 64 KB blocks on first touch, and only written blocks are copied back. On v2412 hotBoxes (751k cells) a move copied 158 MB in and 61 MB back before; it now copies 2.4 MB in and 1.7 MB back. Results are byte-identical. It is opt-in until a GPU timing confirms it.
- The incompressible solvers' momentum assembly holds less memory at its peak. The non-orthogonal correction of the stress Laplacian is no longer kept on the momentum matrix, which matches OpenFOAM for fields that are not fluxRequired. The stress tensor field is freed as soon as its divergence is formed. Results are unchanged.
- The momentum equation's Laplacian forms its discarded non-orthogonal flux correction in the correction's own array, saving one face vector per face at the momentum assembly (about 4% of the peak on motorBike). Results are unchanged.
- Laplacian mesh motion (displacement/velocity Laplacian solvers): the cell motion is interpolated to the points on the device with a stencil kept per mesh topology, and the step reuses the geometry the device already computed at the last move instead of computing it again on the host. Results are unchanged; `VELA_MOTION_HOST_INTERPOLATION=1` selects the host version. A 1M-cell deforming box runs 13% faster per step on 4 CPU threads.
- Moving meshes: the GAMG face-area weights, the forces function object's mesh geometry and an unused mesh-flux copy no longer come back from the device after every mesh move.
- Decomposed runs with OpenFOAM 13/14 non-conformal couples no longer keep the whole undecomposed mesh on every processor. Each processor now holds only the couple region (the faces at the couples' original and cyclic patches and the cells next to them), gathered from every processor's own faces, so memory per processor follows the couples' size instead of the mesh's. Results are byte-identical. (A case meshed in parallel without decomposePar's addressing is still merged once at start-up to number its faces, and the merged mesh is then dropped.) Couples between regions (`nonConformalMappedWall`) still use the whole mesh.
- OpenFOAM 13 non-conformal couples on moving meshes now move on the device: the geometry and the mesh arrays are built there, and only the couple faces go to the host for the stitch. On a 110k-cell mixerVessel2D, the copies per time step fall from 79 MB to 28 MB to the device and from 26 MB to 5 MB back to the host, with bit-identical results. Unchanged start points of a move are no longer uploaded again, on every moving mesh.
- Decomposed runs with moving non-conformal couples keep far fewer placeholder faces on their processor couple patches: each one is now sized from the neighbouring processor's share of the other side of the couple, not the whole patch. On a 76k-cell OpenFOAM 14 mixerVessel on 4 ranks this cuts peak memory per rank from 500–557 MB to 355–407 MB, with identical results.
- Decomposed OpenFOAM 13 non-conformal couples: each process stitches only
  the faces around the couples (and the cells next to their original
  faces) after a move, and gathers only those faces' moved points, instead
  of the whole mesh's geometry and points. Results are unchanged to the last
  bit; the host cost per move now follows the couples' size, not the mesh's.
- cellVolumeWeight overset stencils compute the cell overlaps in one
  parallel pass before the donor walk by default. Results are bitwise the
  same as before (checked on nine cellVolumeWeight cases, serial and on two
  processors); on an A100, twoSimpleRotors (overInterDyMFoam, the one case
  measured) ran 36% faster per step. `VELA_OVERSET_BATCH=0` turns it off.
- Decomposed overset runs with inverseDistance, trackingInverseDistance or
  leastSquares search only each processor's own cells, so a processor no
  longer holds the whole mesh: on a 460k-cell cylinder on 4 processors, peak
  memory per processor fell from 1.1 GB to 0.66-0.72 GB. Results are
  bitwise those of the whole-mesh search, including donors that OpenFOAM's
  face-cell walk order decides. `VELA_OVERSET_WHOLE_MESH=1` keeps the old
  search; cellVolumeWeight cases still use it.
- Overset (inverseDistance) stencil updates keep the zone subsets and cell-face lists between steps while the topology is unchanged, work out each cell's point box once, and mark holes on several host threads. Results are unchanged.
- Decomposed `dynamicRefineFvMesh` runs (OpenFOAM v1912 and v2412 cases) refine and unrefine each processor's own mesh, as OpenFOAM's hexRef8 does, instead of keeping the whole mesh on every processor. Host memory per processor now follows its own part of the mesh: a 262k-cell cavity refined to 2M cells on 4 processors needs about 2 GB per processor, where before it ran out of memory at 1.4M cells. This covers mesh zones, restarts from processor meshes and v2412 moving meshes (points0 is mapped with the bounding boxes of the whole mesh, as OpenFOAM does). OpenFOAM 13/14 `refiner` cases still refine the whole mesh on every processor, so that a decomposed run matches the serial one. `VELA_LOCAL_REFINER=0` selects the whole-mesh path everywhere.
- `vela polyHexcoreMesh`: wall layers copy the faces far from the walls once instead of on every shrink pass. On motorBike with 5.27M cells the layer stage takes 18 s instead of 26 s, and the mesh is unchanged.
- `vela polyHexcoreMesh` refines faster: a cube left whole by a refinement pass keeps its tested level instead of being tested again. On a 5.3M-cell motorBike the refinement passes take 8 s instead of 20 s, with the same mesh.
- simpleFoam frees the momentum matrix before the pressure solve (its last use is the corrector's A, H and H1), lowering the peak on motorBike by about 2%. Results are unchanged.
- `snappyHexMesh -parallel` per processor exchanges the values of points shared between processors with the processors holding them only, instead of gathering every processor's on every processor: snapping is several times faster on 16 or more processors.
- `snappyHexMesh` castellation needs about 15–20% less CPU: the mesh geometry is reused while the mesh is unchanged, and the hex refinement engine sorts its faces by owner, skips the unrefinement-only pass after a refinement, and orders the new faces without per-cell allocations. Meshes and logs are unchanged.
- GPU builds keep one colour-ordered copy of each smoothed matrix's coefficients instead of also a row-ordered one, which cuts GPU memory per cell. CPU builds keep both, which is about 2.5% faster per step there. `VELA_SWEEP_ROW_COPY=1` keeps both on the GPU as well. Results are unchanged.
- Steady incompressible runs use less memory (about 8% on the motorBike tutorial): simpleFoam-style solvers free the momentum matrix before the turbulence update, as OpenFOAM's simpleFoam does, and the matrix colouring cache keys on a hash of the matrix structure instead of keeping copies of it. Results are unchanged.
- `vela surfaceOrient` needs about as much memory as OpenFOAM (5.2 GB against 4.9 GB on a 12.6 million triangle surface; it ran out of memory before), so the v2606 distributedTriSurfaceMesh tutorial runs.
- TDAC cases with mechanism reduction (DAC) and no table solve all cells in one
  batch, on the GPU or on all CPU threads. They used one host thread, which made
  reduction 8 times slower than no reduction on a GPU. Results are
  bit-identical on the CPU; on four CPU cores the solver step is about 3 times
  faster.
- kOmegaSST frees grad(U) and grad(omega) as soon as its update has used them (DES variants keep grad(U)), lowering the turbulence update's memory by about 100 bytes per cell. A memory report (`VELA_MEM_REPORT=1`) also names the stage that reached the peak and the total memory when each owner was at its largest. Results are unchanged.

## [0.11.0] - 2026-12-28

### Highlights

- **Wrong results fixed.** These cases ran without a warning and gave a
  different answer from the OpenFOAM version they are written for. Rerun
  them with 0.11.0:
  - **v2412 and v2606 Crank-Nicolson** in every solver, restart or not
    (the icoFoam cavity was 1e-3 off from step 2, damBreak 0.16 off in phi).
    v1912 and OpenFOAM 13/14 cases were not affected.
  - **Boundary conditions per version:** the wall-function blending
    defaults in v2412/v2606, the OpenFOAM 13/14 Spalding and nutU
    iterations, and v2412/v2606 `externalWallHeatFluxTemperature` with
    emissivity or relaxation (up to 160 K off). Also the decomposed starts
    of `uniformTotalPressure` (up to 1.2% in p), `uniformFixedValue` and
    `inletOutlet`.
  - **v2412:** SpalartAllmaras with `nutk` wall functions, alphat drift
    with `turbulence off` in compressible solvers, VoF Crank-Nicolson, and
    vector and tensor TVD limiting.
  - **OpenFOAM 13/14:** VoF with alpha sub-cycles (alpha flux 2e-3 off),
    RNGkEpsilon, LaunderSharmaKE and kOmega on stitched walls, restarts
    (`beginTime`, Crank-Nicolson state, the fluid regions' `rho`), and
    blockMesh `units [mm];`, which was ignored, so meshes came out 1000
    times too large.
  - **GPU builds:** Lagrangian parcels tracked on the device missed tet
    faces, so they never reached walls and films absorbed nothing.
- **New:** kOmega2006 for OpenFOAM 13/14, the `massFlowRate` outlet and swirl
  inlet conditions, decomposed runs of thermal baffles, shells and films, more
  OpenFOAM 13/14 multiphaseEuler wall boiling, and OpenFOAM 14 field
  functions, chemistry and XiFluid.
- **Meshing:** `vela polyHexcoreMesh` meshes straight from a case's
  `snappyHexMeshDict` and refines as snappyHexMesh does. It now also grows
  layers on the domain sides, and the propeller and mixerVesselAMI meshes pass
  checkMesh.
- **Packages:** the Windows zip is back. 0.10.0 has none, because a new
  function object didn't build on Windows. The release workflow gives the
  CUDA package 150 minutes and can rebuild one package flavour from an
  existing tag.

### Known issues

Each of these gives a wrong result without a warning in every release up to
0.11.0. The fixes are in testing for the next release:

- OpenFOAM 13/14 compressible and buoyant cases with `CrankNicolson` are up
  to 1e-1 off ([PR 681](https://github.com/OmarZaki96/VelaCFD/pull/681)).
- k-epsilon and k-omega SST on 2 or more processes are off next to processor
  boundaries, by 1e-4 and 1.5e-3
  ([PR 677](https://github.com/OmarZaki96/VelaCFD/pull/677)).

### Added

- `flowRateOutletVelocity` takes `massFlowRate` (with the `rho` field or a constant `rhoOutlet`), matching v1912, v2412, v2606, OpenFOAM 13 and 14, serial and decomposed.
- `swirlFlowRateInletVelocity`, in both forms: OpenFOAM.com (v1912, v2412, v2606: `flowRate`, `rpm`) and Foundation (OpenFOAM 13, 14: `volumetricFlowRate`/`massFlowRate`, `radialVelocity`, `omega`/`rpm`/`tangentialVelocity`, with the constant Function2 forms). Matches each release to 1e-12, serial and decomposed.
- Single-region `externalWallHeatFluxTemperature` takes `emissivity` and `relaxation` (v1912, v2412 and v2606 forms).
- `velocityFilmShell` (v2412 kinematicThinFilm) films run in decomposed cases. The film's faces are mapped to each processor's faces, the film reads system/ and faOptions from the case directory, and its Courant number is reduced over the processors. The v2412 film tutorials without particles (inclinedPlaneFilm, filmPanel0) match OpenFOAM v2412 on 2 processors to 1e-13. Films coupled to particle clouds, immersed bodies (kinematicThinFilmIBM) and filmSeparation are still refused when decomposed.
- OpenFOAM 13 `interRegionHeatTransfer` and `interRegionPorosityForce` run in decomposed cases (such as multiRegion/CHT/heatExchanger): each processor's cells are intersected with the other region's cells of every processor. The decomposed exchanger equals the serial one to 1e-13 (gate `foundationSteadyHeatTransfer`). The v1912 forms still run serially only.
- `thermalBaffle1D` runs in decomposed cases: `vela decomposePar` writes its v1912 and v2412 forms (as OpenFOAM's decomposePar does), and the two sides of a baffle may be on different processors. Validated against OpenFOAM v2412's own 10-processor run of circuitBoardCooling's 1D baffle (gate `v2412Baffle1DDecomposed`).
- `compressible::thermalShell` (OpenFOAM v2412/v2606 finite-area thermal shells) now runs in decomposed (`-parallel`) cases instead of being refused. hotRoomWithThermalShell on 2 processors matches OpenFOAM v2412's 2-processor run to 1e-8 (shell temperature 2e-14).
- `vibrationShell` (v2412 KirchhoffShell plates) runs in decomposed cases: the plate's faces are mapped to each processor's faces, the plate's Laplacians take the neighbouring processor's values on processor edges, and `vela decomposePar`/`reconstructPar` write OpenFOAM v2412's forms of `acousticWaveTransmissive` and the finite-area `clampedPlate`. Two-processor runs match OpenFOAM v2412's two-processor runs to 1e-13.
- OpenFOAM 13/14 cases: the kOmega2006 RAS model (Wilcox 2006: cross-diffusion, vortex-stretching factor in the omega dissipation, stress limiter in nut), incompressible and compressible. Vela refused it before.
- Multi-region OpenFOAM 13 cases run the `region <name>` function objects of a `multiphaseEuler` region (wallBoilingProperty, wallHeatFlux, surfaceFieldValue, writeObjects, ...), as they already did for fluid regions. multiRegion/CHT/wallBoiling on 4 processors matches OpenFOAM 13's decomposed run (2e-10), its wall heat fluxes included.
- `wallHeatFlux` with `phase` covers the moving phases of OpenFOAM 13 `multiphaseEuler` (Fourier and eddyDiffusivity: alpha (kappa + Cp alphat) snGrad(T); unityLewis models: alpha alphaEff snGrad(he)).
- `wallHeatFlux` runs in the solid regions of multi-region cases (`region solid`: kappa snGrad(T), a coupled wall's from its coefficients). OpenFOAM 13 cases get OpenFOAM 13's file (min, max, Q and q per patch, with a row at the start time, the walls as read). multiRegion/CHT/wallBoiling's solid and phase files match OpenFOAM 13 row for row.
- `writeObjects` writes OpenFOAM 13's stored phase thermo fields `mu.<phase>`, `psi.<phase>` and `kappa.<phase>` in `multiphaseEuler` cases (they were reported as not fields of the run).
- OpenFOAM 13 and 14 multiphaseEuler: wall boiling into a population balance. The `wallBoiling` fvModel's nucleation source on the size groups (`nucleationSizeGroup`, OpenFOAM 14's `nucleationGroupFraction`) puts each cell's departure volume into the groups with OpenFOAM's volume allocation. OpenFOAM 14's renamed `distributionGroupFraction` and `interfacialGrowthGroupFraction` sources are read too. This runs the wallBoilingPolydisperse tutorials (OpenFOAM 13 and 14), which match OpenFOAM to about 1e-8 with boiling from the first step. Gate: case `poly` of `of13EulerWallBoiling`.
- OpenFOAM 13 and 14 multiphaseEuler `phaseSurfaceBoiling` fvModel (boiling on the surface of a stationary phase, as in the boilingBed tutorial): surface temperature from the liquid-solid two-resistance heat transfer, wetted fraction, departure diameter and frequency, nucleation site density, evaporation and quenching fluxes, with OpenFOAM 14's latent heat at the saturation temperature. Also the `residualDiameter` diameter model, the `Gunn` and `nonSpherical` heat transfer models and `scalarSemiImplicitSource` on the OpenFOAM 13 path. boilingBed matches OpenFOAM 13 to about 1e-10 over 2 s; gates `of13EulerSurfaceBoiling` and `of14EulerSurfaceBoiling`.
- OpenFOAM 13 and 14 multiphaseEuler cases now write `alphaRhoPhi.<phase>` and `continuityError.<phase>` as OpenFOAM does, and `writeObjects` finds them.
- OpenFOAM 13 and 14 `wallHeatFlux` with `phase` for a stationary solid phase of multiphaseEuler (the field `wallHeatFlux.<phase>` and its file), as in boilingBed.
- OpenFOAM 13/14 multiphaseEuler: wall boiling and phase change with a population balance that spans several velocity groups (wallBoilingPolydisperseTwoGroups). Bubble growth that crosses from one velocity group to the next now moves mass, momentum and enthalpy between the two phases, as OpenFOAM's populationBalanceSystem does.
- OpenFOAM 14 chemistry: `chemistryProperties` without `chemistryType`, with the ODE solver in `ode { solver seulex; }`, runs as OpenFOAM 13's chemistryModel (counterFlowFlame2D, its GRI and LTS variants, nc7h16 match OpenFOAM 14). ISAT tabulation stays refused for OpenFOAM 14 cases.
- OpenFOAM 14 `waveAlpha` and `waveVelocity` field functions as an `internalField`, and those boundary conditions without a `value` entry, which start from the cell values (waveSubSurface matches OpenFOAM 14).
- OpenFOAM 14 `coded` field functions as an `internalField` and as the value of `functionalFixedValue` (pipeCyclic and both blockedChannel tutorials match OpenFOAM 14); `$name` variables in coded code are expanded from the dictionary, as OpenFOAM does.
- OpenFOAM 14 atmospheric boundary layer cases: the `atmosphericBoundaryLayer` field functions for `internalField`, the `atmosphericBoundaryLayerVelocity`, `...TurbulentKineticEnergy` and `...TurbulentEpsilon` inlets and `nutAtmosphericBoundaryLayerWallFunction`, all reading `constant/atmosphericBoundaryLayerProperties` (with the `Ulower`, `kLower` and `epsilonLower` offsets).
- OpenFOAM 14 `surfaces` field functions (`internalField` and `functionalFixedValue` values): cylinder, sphere and plane surfaces blend the field by the cut-cell fraction inside each, as OpenFOAM 14 computes it.
- OpenFOAM 14 `XiFluid` in its OpenFOAM 14 form (unburnt and burnt gas thermos, the bounded b predictor with its MULES corrector, h.u and h.b) for laminar flow and RAS (each gas's eddy diffusivity alphat.u and alphat.b), homogeneous gases, the constant, Gulder and RaviPetersen unstrained flame speeds, uniformConstant, equilibrium and transport Xi (constant or Gulder XiEq, KTS generation), and bXiIgnited, constantbXiIgnition and bXiKernelCorr ignition; the 1Dlaminar, 1D and moriyoshiHomogeneous (propane and hydrogen) tutorials match OpenFOAM 14. Other OpenFOAM 14 XiFluid models are refused.
- blockMesh reads OpenFOAM 14's `units [mm];` length unit (it was ignored, so such meshes came out 1000 times too large).
- OpenFOAM 14 multiphaseEuler wall boiling: OpenFOAM 14's name for the wall boiling alphat condition, `alphatPhaseChangeWallFunction`, is read (and written back as given). `wallBoilingIATE` runs and matches OpenFOAM 14.
- `vela polyHexcoreMesh`: with layers and no mitring, a note names flat mitring when most sharp convex edges lie between flat faces (boxes, buildings), where default layers can lower the drag and make the solver diverge.
- `vela polyHexcoreMesh` meshes straight from a case's `snappyHexMeshDict` (OpenFOAM v1912, v2412 and 13 forms) and its blockMesh background when there is no `polyHexcoreMeshDict`; settings it cannot use are reported as notices, and `-writeDict <file>` writes the translation out to edit (`-fromSnappy` forces it). Of the 125 snappyHexMesh tutorials of the three versions, 107 mesh this way (82 pass every checkMesh test); the coverage table is in docs/poly-hexcore-guide.md.
- polyHexcoreMesh refinement regions work on any closed shape (spheres, cylinders, collections, surface files) and in modes `outside` and `distance` (`levels ((d l) ...)`), as in snappyHexMesh; a shape that is only a refinement region is no longer meshed as a wall. Spheres take `radius (rx ry rz)` (OpenFOAM v2412 spheroids).
- polyHexcoreMesh supports snappyHexMesh's `curvatureLevel` on surfaces (refinement until n cubes span the radius of curvature; block_with_curvature meshes, 11.2k cells against snappyHexMesh's 9.4k) and `limitRegions` boxes (`refinement { limits { ... } }`), and a snappyHexMeshDict with `snap false` gives the staircase core (`cutCells false`), as snappyHexMesh's castellated mesh.
- `vela polyHexcoreMesh`: `layerControls { mitreFlatSpan n; mitreFlatAngle a; }` mitres wall-layer corners only between faces that stay flat out to n layer thicknesses (off by default), and the offset-surface notice counts mitred points.
- OpenFOAM v2412 `meshedSurface` sampling with `maxDistance` and `defaultValue` (faces and points farther than the distance take the field's default, zero without one) and with `interpolate true` (point values with v2412's default point scheme, `cellPoint`; `interpolationScheme cell` gives the cell value). `surfaceFieldValue` reads v2412's `weightFields` (the product of the weight fields). Together they let v2412's rhoSimpleFoam `squareBend` tutorial run with its sampling, matching v2412.
- OpenFOAM v2606's fused incompressible models `incompressibleKOmegaSST` and `incompressibleKEpsilon` (libfusedTurbulenceModels) run as kOmegaSST and kEpsilon, and `fusedLeastSquares` runs as leastSquares, like `fusedGauss` runs as Gauss. In v2606 these give bit-identical fields to the plain models and schemes (pitzDaily_fused).

### Changed

- `vela polyHexcoreMesh` now collapses the short edges of faces left highly skewed by the cut (tiny triangles and thin strips where a thin sheet's edge or a sharp edge crosses a cube), where no face around gets more skewed or non-orthogonal and every cell stays valid. On by default; `collapseSkewedEdges false;` turns it off. motorBike passes checkMesh at tutorial size with and without layers (2 skewed faces each before), with the same drag. On the 42-tutorial survey, 35 pass every check (29 before). Points on the box's sides and on zone surfaces don't move.
- `vela polyHexcoreMesh` now grows wall layers on domain box sides, such as the ground under a body, when the layers are grown from the surface. Before, those sides got no layers because no surface lies under them. On motorBike this raises layer coverage from 61% to 74% of the layered wall faces. Drag stays the same (Cd 0.4252 against 0.4255), and the skewed faces are the same 2.
- `vela polyHexcoreMesh` reading a snappyHexMeshDict now refines as snappyHexMesh does: a surface also refines both cells of every face whose centre-to-centre line crosses it (new `refinement { surfaceMarking centreLines; }`; the default, `crossed`, is unchanged), and `nCellsBetweenLevels` is read as snappyHexMesh's distance in background edge lengths, so graded and stretched backgrounds get a thinner band, with a notice. Cell counts come close to snappyHexMesh's: motorBike 441k -> 342k cells (snappyHexMesh 354k) with the same drag, the lumpedPointMotion building 1.06M -> about 480k (498k), propeller 556k (526k).
- ESI cases (v2412 and later) whose turbulence model needs the wall distance but whose `fvSchemes` has no `wallDist { method ...; }` now get a notice: OpenFOAM stops there, VelaCFD uses meshWave.
- `smoothSolver` with the `DIC`, `DILU`, `FDIC`, `DICGaussSeidel` or `DILUGaussSeidel` smoothers now gives a notice that these run as Gauss-Seidel sweeps, so with `relTol` or a loose tolerance the solution stops at a different point than OpenFOAM's.

### Fixed

- Boundary conditions now follow the OpenFOAM release a case is written for where their behaviour changed between releases:
  - OpenFOAM v2412/v2606: wall-function `blending` (stepwise, max, binomial, exponential, tanh; `n`) on nutkWallFunction, nutUWallFunction, epsilonWallFunction and omegaWallFunction (before: refused, or ignored on omega walls); omegaWallFunction no longer reads the removed `blended` switch; kLowReWallFunction reads its own Cmu, kappa and E (was up to 0.9% off in k); uniformFixedGradient starts from its `value` with a zero gradient until the first update; flowRateInletVelocity no longer reads the OpenFOAM 13 `profile` entry (was 29% off).
  - OpenFOAM 13/14: nutUSpaldingWallFunction ignores `maxIter`/`tolerance` (0.2%); nutUWallFunction's yPlus iteration; nutURoughWallFunction with per-face `Ks`/`Cs` (was refused); flowRateInletVelocity ignores `extrapolateProfile` (12%); surfaceNormalFixedValue ignores `ramp` (the velocity was wrong by a factor of up to 12); fixedMean is evaluated at construction (3.7%).
  - All releases: pressureNormalInletOutletVelocity and pressureDirectedInletOutletVelocity keep their file value until their first evaluation (5% in U when used at an outlet); outletInlet velocity is no longer treated as assignable (the outlet velocity was wrong by more than 100% after the first pressure correction).
  - OpenFOAM 13/14 external heat-flux walls (externalTemperature and its alias externalWallHeatFluxTemperature) on a single-region fluid fix their value as OpenFOAM's do (VelaCFD used ESI's rule: T and U about 0.1% off after one step); `mode` is no longer required there, OpenFOAM 14's layered `h {type externalWallLayersHeatTransferCoefficient; ...}` is read and bare layers are ignored as OpenFOAM 14 does; externalTemperature is accepted on single-region compressible fluids (was refused).
  - All releases: an energy boundary condition derived from a mixed temperature starts with valueFraction 0, as OpenFOAM's mixedEnergy.
- `vela decomposePar` (and `redistributePar`) kept a `uniformTotalPressure` value entry, where OpenFOAM's mapping constructor sets it to `p0` at the current time in every release, and re-evaluated `uniformFixedValue` where v1912/v2412 keep its value entry (OpenFOAM 13/14 still re-evaluate). A decomposed run started from the wrong boundary values: up to 1.2% after a few iterations against OpenFOAM's decomposed run.
- v2412/v2606: `vela decomposePar` and the other field-writing utilities started an `inletOutlet`/`outletInlet` without a value entry from `inletValue`; v2412 starts it from the cell values next to the patch. Up to 3e-4 against OpenFOAM's decomposed run.
- Decomposed runs: `pressureInletVelocity` and its variants, `semiPermeableBaffle*`, `specieTransferVelocity` and `plenumPressure` stopped on a processor without faces of their patch, and `fixedMean` hung there.
- OpenFOAM 13/14: `vela decomposePar` wrote `pressureInletOutletVelocity`'s `tangentialVelocity` as a field; it is a Function1 of time there (written `{ type uniform; value ...; }`), so the decomposed run stopped.
- v2412/v2606: `vela decomposePar` refused `surfaceNormalFixedValue` with a `ramp` and `fanPressure` with an inline `fanCurve` Function1; both are now written as v2412 writes them.
- v2412/v2606 `externalWallHeatFluxTemperature` with `emissivity` or `relaxation` followed v1912's formulas, in multi-region runs too. v2412 changed both: the radiative coefficient now uses the outer surface temperature, iterated behind the layers, and is added to `h` before the layers; relaxation now blends the previous and new coefficients, where v1912 relaxed towards the wall temperature. Wall temperatures were off by up to tens of percent with relaxation.
- v2412/v2606 `externalWallHeatFluxTemperature` is written back in OpenFOAM's form: mode, the conductivity entries, `Q`/`q`/`h`/`Ta`, the coefficient mode's non-default `relaxation`/`emissivity` and layers, `qr` (with `qrRelaxation`/`qrPrevious` only when not `none`), then `refValue`, `refGradient`, `valueFraction` and `value`. Single-region (`solidFoam`) and multi-region.
- `vela createBaffles` reads field files that `#include "<constant>/..."` (annularThermalMixer's 0/T and caseSettings) instead of stopping with "needs the case directory".
- `vela decomposePar` no longer refuses a switch written as a number (such as `lowReCorrection 0` in the epsilon files createBaffles writes).
- `decomposePar` (v2412/v2606 cases) no longer refuses a `pointMesh/boundary` that has no `meshPoint` patches, such as the one OpenFOAM writes for overset cases. Like OpenFOAM, it writes no processor point mesh then.
- Euler-Euler solvers: convection terms that use `linearUpwind <gradient name>` (phase and mixture k-epsilon, kinetic-theory Theta, phase fractions, energy, kinetic energy and momentum) now use the named gradient scheme instead of `grad(<field>)`. A `limited` gradient on the mixture k-epsilon of an OpenFOAM 13 case was ignored before.
- OpenFOAM 13/14 VoF cases with alpha sub-cycles now keep the sub-cycles' time-weighted mean alpha flux as the step's flux, as OpenFOAM 13/14 do. VelaCFD kept and wrote the last sub-cycle's, so the written `alphaPhi.<phase>` was off on faces where the flux changed between sub-cycles (2e-3 at the walls in capillaryRise), and so was the next step's Crank-Nicolson old flux. OpenFOAM.com cases keep the last sub-cycle's, as before.
- GPU builds: parcels moved in parallel on the device now cross tet faces with OpenFOAM v1912's tracking. Before this fix, `std::isnormal` in device code was false for every value, so no tet hit was ever found. Parcels then slid along the first tet face they met and never reached a wall. v2412 `kinematicSurfaceFilm` cases absorbed no parcels on the GPU because of this.
- OpenFOAM 13/14 cases write `beginTime` in `<time>/uniform/time` (with the time value at 18 digits and OpenFOAM's blank lines) and read it back on a restart, with controlDict's `beginTime` taking precedence. runTime writes now count from it, so a run restarted from a time off the write grid writes at the same times as OpenFOAM (before, Vela counted from the restart time).
- `wallHeatFlux` of an OpenFOAM 13 phase takes the wall's snGrad from a mixed condition's coefficients, as OpenFOAM does (a coupled wall's coefficients change after its last evaluation): the wall boiling tutorial's flux was off by 4e-5.
- `writeObjects` writes a phase's thermo field found by its OpenFOAM name (`h.liquid`, `rho.liquid`) under that name and with its dimensions; it wrote both phases to `h` and `thermo:rho`.
- OpenFOAM 13 Crank-Nicolson restarts read the scheme's saved state (`CrankNicolson:ddt0(U)`, `CrankNicolson:ddtCorrDdt0(phi)`, ...) and write it back under the same names. Before, only OpenFOAM 14 cases did, and OpenFOAM 13 restarts started the scheme cold (p up to 100% off).
- OpenFOAM 13 population balance: the size-group equations use linearUpwind's named gradient (for example `Gauss linearUpwind limited`) instead of the field's own gradient scheme. Before this fix, a cell that gained gas for the first time could keep up to a quarter of its bubbles in the wrong size group.
- OpenFOAM 13/14 multiphaseEuler: the first step's old-time velocity boundary values are now the evaluated condition, not a `value` entry in the case file that differs from it (pressureInletOutletVelocity outlets). This removed a 2% outlet-flux gap in a near-empty phase.
- OpenFOAM 13/14 multiphaseEuler IATE: the interfacial curvature equation now uses the gradient that `linearUpwind` names (`Gauss linearUpwind limited` takes gradSchemes' `limited`); it used `grad(kappai)`, which drifted 3e-4 next to walls in `wallBoilingIATE` within 8 steps. The tutorial now matches OpenFOAM 13 and 14 to 3e-10. New case `iateLU` in the `foundationMultiphaseEuler` gate.
- OpenFOAM 13 and 14 multiphaseEuler: the moving-phase fraction sum on boundary faces next to a stationary phase now follows OpenFOAM 13 (it kept v1912's fixed-value faces, which gave an infinite mixture density at inlets where a phase is absent).
- OpenFOAM 13 `prghTotalPressure` no longer reports its `p` entry as unused.
- OpenFOAM 13 RNGkEpsilon, LaunderSharmaKE and kOmega with wall functions on non-conformal (stitched) walls: the wall cells are constrained in part, as OpenFOAM 13 does and as kEpsilon already was, and RNGkEpsilon and kOmega use OpenFOAM 13's production forms ((C1 - R) G epsilon/k with R from the epsilon before the wall functions; gamma G omega/k) and kOmega OpenFOAM 13's omega bound. On oscillatingInlet these were 8e-2 to 36 (relative) off after 3 steps; they now match to 1e-12.
- OpenFOAM 13/14 fluid regions read their written `rho` on a restart and write it at every write time, as OpenFOAM 13's fluid modules do. A restarted run used the thermo's density of the written p and T instead, which shifted the pressure level by about 1e-9 of p in the first step. With `hydrostaticInitialisation`, a restart also keeps `p_rgh` as read.
- OpenFOAM 13/14 reacting parcels restart without a `mass0` file, which OpenFOAM 13 does not write for them; `mass0` starts from the parcel mass.
- Decomposed TDAC runs (chemistry `reduction`): a specie that the reduction makes active on any processor is now active on all of them, as over the whole mesh in a serial run. Each processor kept its own set, so processors solved different species equations and the run hung.
- polyHexcoreMesh reads OpenFOAM 13's nested `transform { coordinateSystem { ... } }` in surface collections (iglooWithFridges' fridges were placed at the origin and lost 97% of their area), and v2412's `insidePoints` on zone surfaces.
- polyHexcoreMesh finds where to start when locationInMesh lies on a surface (rotated_block), inside a zone thinner than a cube (rotorDisk) or deep in a sharp corner.
- polyHexcoreMesh gives the slivers of box side left where a surface touches the box (propeller's outer cylinder in its blockMesh box) the surface's patch, so the box patch no longer keeps a few stray faces that the case's field files have no entry for.
- polyHexcoreMesh builds a cell zone inside or outside an open zone surface with no insidePoint, taking the side from the surface normals as OpenFOAM does (annularThermalMixer); an open surface that nothing closes off is still refused.
- polyHexcoreMesh gives zone faces left without a partner where a zone surface crosses a wall (OpenFOAM 13 propeller's cylinder cap through the shaft) the wall's patch, instead of leaving a stray zone patch; it also looked for them in the wrong patches once a zone side's patch had emptied.
- polyHexcoreMesh no longer drops a cell along an edge of a zone surface that crosses the lattice at an angle (v2412 rotated_block) when only its tiny zone face faces back: it merges across the zone instead, so the zone keeps no hole walled by unpartnered faces (25 there before, 6 tiny ones at two corners now).
- A snappyHexMeshDict's background sides of type `empty` stay `empty` (they were written as `patch`, so 2-D cases such as cylinder2D failed OpenFOAM's 2-D checks).
- polyHexcoreMesh keeps one face per cell on each empty side of a 2-D mesh where a small cut piece merged into its neighbour (cylinder2D with snapping on failed OpenFOAM's 2-D check).
- polyHexcoreMesh refuses a snappyHexMeshDict with several `locationsInMesh` (a multi-region mesh) instead of meshing the first region alone.
- polyHexcoreMesh's patch area check clips the surface to the mesh box, so a wing that runs out through the domain's sides is no longer reported as short (airfoilWithLayers).
- polyHexcoreMesh's layers allow a volume ratio of up to 10 over the first layer's thickness unless `maxVolumeRatio` is set, so many very thin layers (airfoilWithLayers' 20) are grown instead of all refused.
- polyHexcoreMesh's patch area check leaves out surface parts lying on a domain side even where cut points sit slightly past it (iglooWithFridges' fridges were reported 11% short).
- `vela polyHexcoreMesh`: a cell left with an inverted face pyramid before the layers (seen on windAroundBuildings with mitred layer corners, at a building's foot) is now dropped, so checkMesh passes.
- `vela polyHexcoreMesh`: `layerControls { mitreEdges true; }` now also sets `convexFeatureAngle 120` and `sharpEdgeAngle 45` unless they are given, and an empty `layerControls` block no longer changes the mesh (the offset surface's thickness smoothing used a different count without one).
- `vela polyHexcoreMesh`: an internal face whose pyramid from a cell centre is inverted (checkMesh's face-pyramid error, a concave merged cell) now joins its two cells in the final merge pass (mixerVesselAMI from its snappyHexMeshDict: 4 inverted faces -> Mesh OK).
- `vela polyHexcoreMesh`: skewed faces on a zone surface (a rotating zone's cylinder) can now have a short edge collapsed, since both sides share the point; the two propeller tutorials pass checkMesh (survey 37 of 42).
- `polyHexcoreMesh`: a closed zone surface whose faces are lost in cut cells where it crosses a wall (the propeller tutorial's rotating zone at the stem, one level coarser or finer than the tutorial) no longer leaks: the faces between cells on opposite sides around the leak are closed and the zone floods redone, instead of falling back to a per-cell inside test that gave a stepped zone boundary. Blade-edge refinement (`edgeRefinement`) no longer refines at a zone surface's rim, where it made slivers that broke cyclicAMI interfaces.
- `polyHexcoreMesh`: a zone surface that crosses a wall inside one cube (the propeller's rotating zone at the stem) keeps its piece of the surface there: the points where it crosses the wall's edges are added and the wall face is split along the line between them, so every zone face stays on the surface and cyclicAMI interfaces match after rotation.
- The release workflow gives the package builds 150 minutes (the CUDA build of v0.10.0 was cancelled at 90) and takes a `packages_only` input (`cpu` or `cuda`) that builds one flavour from an existing tag and attaches it to that release.
- OpenFOAM v2412 cases with `CrankNicolson`: the old-time `ddt0` fields now advance once per time step, at their first use, as v2412 does (v1912 re-evaluates them at every use). The second and later steps of icoFoam, pimpleFoam, interFoam, the compressible and Euler solvers moved by up to 2e-3 from v2412 before.
- OpenFOAM v2412 `SpalartAllmaras` with `nutkWallFunction`, `nutkRoughWallFunction` or `nutkAtmRoughWallFunction` walls: the wall functions now use v2412's k estimate (from nuTilda and the strain rate) instead of zero, so the wall viscosity matches v2412 (v1912 cases keep k = 0).
- `freestreamPressure` no longer requires `freestreamVelocity` on the same patch: like OpenFOAM v2412 it blends by the patch values of whatever condition U has there (airFoil2D with a `flowRateInletVelocity` or `inletOutlet` U stopped before).
- The 01-bounded schemes (`limitedLinear01`, `vanLeer01`, `MUSCL01`, `Minmod01`) on vector and tensor fields now stop with an error, as in OpenFOAM, instead of running.
- An unknown `smoother` name in `system/fvSolution` now stops with the list of valid names, as OpenFOAM does.
- OpenFOAM v2412 interFoam (and the other solvers on its VoF alpha equation) with `CrankNicolson`: the high-order alpha flux now takes phi and alpha, as v2412 does, instead of the Crank-Nicolson blends v1912 uses (damBreak with CrankNicolson 0.9 was 0.16 off v2412 after three steps). MPPICInterFoam keeps the blends, as in v2412.
- RAS `turbulence off` in compressible solvers: alphat now keeps the value it had at the start (rho nut/Prt), as in OpenFOAM v1912 and v2412, where the model's correct() returns before it updates alphat. VelaCFD recomputed it each step from the current density (hotRoom and angledDuct were 1e-2 off in alphat).
- SpalartAllmaras DES variants now refuse `nutkRoughWallFunction` and `nutkAtmRoughWallFunction` as well as `nutkWallFunction` (they need the DES k).
- TVD schemes on vector and tensor fields (vanLeer, limitedLinear, ... without V) limit on magSqr(U) or tr(sigma); that helper field now has calculated patches, as in OpenFOAM, so a faceLimited or faceMDLimited gradient of it limits on its boundary faces too (planarContraction with faceMDLimited was 1e-6 off in sigma).
- Decomposed finite-area runs of OpenFOAM v2412 cases now use v2412's processor-edge geometry: weights and lPN from skew-corrected lengths to the neighbouring face centre, delta coefficients limited to 0.05 lPN, and non-orthogonal correction vectors on processor edges. Before, the v1912 forms were used, which put non-orthogonal area meshes up to 2.5% off OpenFOAM v2412's decomposed results (film pressure on a sheared film after 10 steps).
- The Windows build compiles again: the v2412 `foamReport` function object read the host name and local time with POSIX-only calls, which stopped the v0.10.0 Windows zip from building. It now uses the platform wrappers the rest of VelaCFD uses (on Windows the host name comes from `COMPUTERNAME`).

### Performance

- `vela polyHexcoreMesh`: the cut cells' face output and agglomeration run more on threads, with the same mesh (6M-cell motorBike with layers, 4 threads: face output 30 to 22 s, agglomeration 22 to 17 s).
- `vela polyHexcoreMesh`: the flood that keeps the cubes connected to locationInMesh uses the same threaded neighbour table (6M-cell motorBike, 4 threads: 6.5 to 3.3 s each, twice per run), with the same mesh.
- `vela polyHexcoreMesh`: the lattice-class stage finds the uncut cubes' neighbours on threads and sizes its tables up front, with the same mesh (6M-cell motorBike, 4 threads: 17 to 9 s).
- `vela polyHexcoreMesh`: the layer stage's per-pass face compaction and the skewed-cell merge's rebuild run in parallel, with the same mesh (6M-cell motorBike with layers: 324 to 284 s on 1 thread, 206 to 199 s on 4).
- `vela polyHexcoreMesh` uses less memory and runs a little faster on large meshes, with the same mesh as before. On motorBike with 4 threads, peak memory went from 3.8 to 3.0 GB at 3.3M cells and from 6.0 to 5.1 GB at 5.9M cells, and meshing time went from 78 to 74 s and from 135 to 132 s. The changes: face point lists are stored in place instead of on the heap, the octree has flat lookup tables, triangle lookups drop distant triangles before sorting, the skewed-face pass sorts in linear time and frees its geometry before rebuilding, and memory is handed back to the system after the cut.

## [0.10.0] - 2026-12-27

### Highlights

- **Wrong results fixed.** This release fixes a batch of cases that ran
  without a warning and gave wrong answers. They were found by audits
  against each OpenFOAM version. If you use any of these, rerun with 0.10.0:
  - powerLaw/generalizedNewtonian viscosity in the free-surface solvers.
  - OpenFOAM 13/14 SpalartAllmaras, kOmega and v2f coefficients, and
    RAS/LES coefficients written directly in the model dictionary.
  - OF13 buoyant cases with rho or p relaxation.
  - Heat-transfer settings that differ between versions.
  - Boundary conditions in decomposed runs (`flowRateInletVelocity`
    profiles among them).
  - Restarts: fieldAverage now continues its averages. Decomposed
    Crank-Nicolson, buoyant and moving-mesh restarts, compressible
    backward restarts and OF13/14 VoF and buoyant restarts now start from
    the right state.
- **OpenFOAM 13 multiphaseEuler** runs with OpenFOAM 13's own algorithm:
  multi-component, reacting and stationary phases, wall boiling, lift and
  turbulent dispersion, per-phase and mixture turbulence, kinetic theory,
  population balances (including titania aerosol), cavitation, moving
  meshes and decomposed runs.
- **OpenFOAM 13 and 14 cases run with only VelaCFD**, from their own Allrun
  scripts, including decomposed Lagrangian clouds, DSMC and MD.
  OpenFOAM 14's field functions, `#codeDict` and blockMesh sweeps are new
  forms too.
- **v2412:** a long list of new forms. snappyHexMesh gains
  `castellatedBufferLayer`, leak closure, `strictRegionSnap` and face
  splitting. Also new: scotch decomposition identical to v2412's, the DMD
  and foamReport function objects, implicit AMI, ZDES2020 shielding and
  `dynamicMotionSolverFvMeshAMI`.
- **Meshing:** poly-hexcore layers keep sharp edges (opt-in `mitreEdges`)
  and refine skewed cells, and `snappyHexMesh -parallel` now works.
- **CI:** two random failures are fixed, the fileHandler gate and a real
  GAMG thread race in `vela ensemble`. The CUDA compile check and the
  OpenFOAM 13 GPU comparison are fixed too.

### Known issues

These are fixed in [PR 658](https://github.com/OmarZaki96/VelaCFD/pull/658),
which is in testing for 0.10.1. Each gives a wrong result without a warning
in every release up to 0.10.0:

- v2412/v2606 wall-function blending defaults (nutk, nutU, epsilon) and the
  exponential blending forms.
- OpenFOAM 13/14 Spalding and nutU wall-function iterations.
- v2412/v2606 `externalWallHeatFluxTemperature` with emissivity or
  relaxation: up to 160 K off.
- Decomposed starts of `uniformTotalPressure` (up to 1.2% off in p),
  `uniformFixedValue`, and v2412 `inletOutlet` without a value.
- `pressureNormal`/`pressureDirectedInletOutletVelocity` start values.

### Added

- OpenFOAM v2412 cyclicACMI forms: the time-varying `scale` of a pair
  (pimpleFoam, simpleFoam), v2412's split of a face's area between the
  coupled and nonOverlapPatch faces, and the wall distance's "more cyclic
  than wall" faces. TJunctionSwitching, which Vela ran without its scale
  (U 0.77 off), now matches v2412; oscillatingInletACMI2D goes from 3e-9 to
  6e-11. Gate `acmiScale2412`.
- `vela blockMesh` on v2412 cases reads gzipped VTK curves for `extrudedCircle` geometry, as v2412 does when only `<file>.gz` exists, and prints v2412's VTK reader report. It accepts vector `prescale` and `scale`, and applies `prescale`/`transform`/`scale` to the final points after projection. It also follows v2412's `extrudedCircle` nearest-point and radial-direction rules and v2412's exact edge end points on `projectCurve` edges. The blockMesh/pipe tutorial is identical, and gate `blockMesh2412` gains a `pipe` case.
- Coded function objects can write `scalarIOField`, `vectorIOField` and `tensorIOField` files and use `tensor::I` (OpenFOAM 13's mesh/refineMesh/sector directions).
- The tutorial compatibility page lists OpenFOAM 14 and v2606 (new or changed tutorials) as early support, with the OpenFOAM 13 forms notice for OpenFOAM 14 cases stated plainly.
- `vela createPatch` on OpenFOAM v2412 cases now adds a face named by two patch sources again as a duplicate face, as v2412 does (one warning, the duplicate last in its patch and in its master face's zone), so a cyclicACMI and its blockage wall can be made from the same faces. The AMI and cyclicACMI coverage log v2412 prints for the new mesh is reproduced; `checkMesh` and `setFields` also log cyclicACMI patches now. The tutorial mesh/createPatch/TJunctionSwitching_createPatch gives v2412's mesh and log.
- `vela decomposePar` method scotch makes OpenFOAM v2412's split on v2412
  cases (same Scotch library, v2412's graph and calls, `processorWeights`,
  `domains`/`domainWeights`), where it was a different balanced split.
  v2412 gives that split on one Scotch thread (`SCOTCH_PTHREAD_NUMBER=1`).
- `vela decomposePar` decomposes OpenFOAM v2412's extra point patches (the meshPoint patches in `constant/polyMesh/pointMesh/boundary`): each processor gets the v2412 `pointMesh/boundary` and `boundaryProcAddressing`, its point fields keep the patch fields of those patches, and `DebugSwitches pointBoundaryMesh` prints the same report. The `sphere7` tutorial's preparation and decomposition now match v2412 exactly.
- `DMD` function object (OpenFOAM v2412, STDMD model): streaming dynamic
  mode decomposition of a field, with the dynamics tables, mode fields and
  first snapshot identical to v2412's, also on a region that `mapFields`
  maps onto. Gate `dmd2412`.
- `vela extrudeMesh` takes v2412's `constructFrom mesh` with
  `sourceFaceZones`: the layers grow from zone faces inside the mesh, the
  cells on the far side move to the new points. The faceZoneExtrusion
  tutorial is identical to v2412, and the `extrudeMesh2412` gate has two new
  cases.
- `faceLimited`, `faceMDLimited` and `Gauss pointLinear` gradients now run on meshes with cyclic and processor patches, serially and decomposed, and match OpenFOAM 13. They were refused there before. On a coupled face only this side is limited, against the neighbour's value across the couple, as OpenFOAM does. ACMI and overset meshes are still refused, and so are moving non-conformal couples. `pointLinear` is also refused across AMI and processorCyclic patches.
- `fieldAverage` continues the averages of an earlier run on a restart, as OpenFOAM does unless `restartOnRestart` or `restartOnOutput` is set: each field's `totalIter` and `totalTime` are written to `<time>/uniform/<name>Properties` (OpenFOAM 13) or `uniform/functionObjects/functionObjectProperties` (v1912, v2412) and read back with the stored means and prime2Means. Averaging used to start again at the start time of every run.
- Opt-in `VELA_GAMG_LOCAL_ORDER=1`: GAMG agglomerates and cuts its DIC
  smoother blocks along a Cuthill-McKee order on levels whose cell
  numbering scatters neighbours (refineMesh/extrudeMesh meshes). The OpenFOAM
  13 wave tutorial's pcorr solve takes 42 V-cycles instead of stopping at
  1000; well-numbered meshes are unchanged.
- `vela blockMesh` on OpenFOAM 13 cases accepts `type triSurface` geometry (including a gzipped file in `constant/geometry`), projects onto geometry when `convertToMeters`/`scale` is not 1, and stops face projection with OpenFOAM 13's rule (absolute floor of 1e-4 per point, judged before the second correction). The ballValve tutorial's mesh now matches OpenFOAM 13's.
- OpenFOAM 13 cases run without an OpenFOAM install: Vela carries its own versions of the `#includeFunc`, `#includeModel`, `#includeConstraint` and `#includeEtc` configuration files those tutorials use (forces, graphs, surfaces, streamlines, field values, scalar transport, TDAC chemistry and others), and `mirrorMesh -dict` finds a bare dictionary name in `system/`.
- OpenFOAM 13 `createBaffles` selects faces with any searchable surface (`type surface` with a cylinder, disk or triSurface, besides plates): the faces whose owner-to-neighbour centre segment crosses the surface, flipped where its normal opposes the segment (mixerVesselHorizontal2DParticles).
- `#codeStream` and coded entries can include `transform.H` and `transformField.H`: `Rx`, `Ry`, `Rz`, `transform` of a vector or a vector field, and `append` of a value or a list (the vertices of OpenFOAM 13's mixerVessel2D blockMesh dictionary).
- `vela decomposePar -allRegions -copyZero [-cellProc]` works in OpenFOAM 13 cases. Each region's mesh is decomposed, and the start time is copied undecomposed to every processor, as OpenFOAM 13 does. `-cellProc` with `-region` is accepted.
- `vela decomposePar -fields -copyZero` copies the start time onto an existing decomposition, as OpenFOAM 13 does (`hotBoxes`).
- `vela decomposePar -allRegions` and `vela reconstructPar -allRegions` handle OpenFOAM 13 cases with couples between regions (`nonConformalMappedWall`, as in multiRegion/CHT/engine2Valve2D): each processor's mapped-wall faces go in blocks by the processor of the neighbour region's cell, with OpenFOAM 13's `procOffsets`, their field values per finite volume face, and reconstruction puts the faces back in OpenFOAM 13's order. Tables with a `units` entry and csv tables (`format csv`) are written in OpenFOAM 13's forms, and reconstructed fields write table rows one per line. The processor files and the reconstructed start time equal OpenFOAM 13's.
- OpenFOAM 13 Lagrangian clouds run decomposed: particles cross processor patches, injection is split by the processors' patch areas and the momentum source is summed across processors, as in OpenFOAM 13. `decomposePar` writes the clouds' processor files and `reconstructPar` (with `-lagrangianFields`) rebuilds them, both as OpenFOAM 13 writes them, so the stackPlume tutorial runs from its own Allrun.
- OpenFOAM 13's `kinematicParticleCloud` function object (the new Lagrangian library, as in the incompressibleFluid/TJunction tutorial) runs decomposed: particles, the `LagrangianDistribution` and `cloudSurfaceDistribution` files (ranges and sums over every process, written by the master) and the state files (local generators in `processorUniform`) are identical to OpenFOAM 13's decomposed run.
- `dsmcInitialise` and `dsmcFoam` run decomposed (`-parallel`): parcels cross processor faces, the logged totals are summed over the processors, processor patch values come from the neighbouring processor, and OpenFOAM 13 cases seed each processor's generator as OpenFOAM 13 does, so supersonicCorner and wedge15Ma5 on 4 processors give OpenFOAM 13's decomposed clouds and fields exactly.
- Decomposed clouds write every processor's `particleCount` in `uniform/lagrangian/<cloud>/cloudProperties`, without the `geometry` entry in OpenFOAM 13 cases, as OpenFOAM 13 does.
- OpenFOAM 13 foamMultiRun cases with `multiphaseEuler` fluid regions beside
  solids (`regionSolvers { fluid multiphaseEuler; solid solid; }`) run in
  OpenFOAM 13's multi-region loop: each phase temperature's
  `multiphaseCoupledTemperature` wall and the solid's `coupledTemperature`
  against the sum over the phases, with the multiphaseEuler time-step rule.
  The multiphaseCoolingCylinder2D tutorial now runs (temperatures, velocities,
  pressure and phase fractions within 1e-12 of OpenFOAM 13 over 5 steps with
  tight solvers). New gate `foundationEulerRegion`.
- OpenFOAM 13 multiphaseEuler cases run decomposed on OpenFOAM 13's own
  multiphaseEuler path (processor patches; cyclic and AMI couples still take
  the v1912 path), including `multiphaseCoupledTemperature` walls between a
  multiphaseEuler fluid region and a solid whose faces sit on other
  processors. The decomposed multiRegion/CHT/wallBoiling tutorial matches
  OpenFOAM 13's 4-processor run to 1e-11 with tight solvers, and the gate
  `foundationEulerRegion` gained a 2-processor case with the fluid and the
  solid split differently.
- OpenFOAM 13 `multiphaseEuler`: multi-component phases (`multicomponentPhaseModel`) with OpenFOAM 13's species equations and `normaliseY`, and the `massDiffusionLimitedPhaseChange` fvModel (saturated and Henry interface compositions, ArdenBuck/Antoine vapour pressure, spherical and Frossling diffusive mass transfer, the interface temperature iteration, several transferring species per model). `bubbleColumnEvaporating` and `bubbleColumnEvaporatingDissolving` now run instead of being refused, and match OpenFOAM 13 to solver tolerance with upwind schemes. Gate `of13EulerEvaporation`.
- OpenFOAM 13 multi-component liquids with the `rPolynomial` equation of state (coefficients mixed by mass fraction, as OpenFOAM 13's coefficient mixture does).
- OpenFOAM 13 `multiphaseEuler`: reacting phases (`reactingPhaseModel`) with the chemistry integrated once per time step and the `laminar` or `PaSR` combustion model in the species and energy equations; the `Qdot` function object for a phase (`phase gas`). `bubbleColumnEvaporatingReacting` runs (with a laminar gas it matches OpenFOAM 13 to 1e-10; the tutorial's own gas kEpsilon is not on this path yet).
- OpenFOAM 13 multiphaseEuler cases with the `heatTransferLimitedPhaseChange` fvModel (constant saturation temperature) now run with OpenFOAM 13's algorithm: the phase change rate is updated at the start of each outer corrector and before each pressure equation, and enters continuity, the compressibility equations, momentum and energy (optionally semi-implicit, latent heat split by the heat transfer coefficients). Two-resistance heat transfer (`constant/heatTransfer` entries `a_dispersedIn_b_inThe_c`: spherical, RanzMarshall, constantNu) and phase `limitTemperature` constraints are supported in these cases too. steamInjection matches OpenFOAM 13 to 1e-12.
- OpenFOAM 13 multiphaseEuler: stationary phases (`pureStationaryPhaseModel`), so the `bed` tutorial runs. The solid keeps its fraction and has no momentum equation. The moving phases are bounded by the void fraction, and the solid solves its own energy equation with isotropic conduction. Drag interfaces displaced by a third phase (`air_water_displacedBy_solid`), the `AttouFerschneider` drag model and `none` blending parameters (a phase that is never continuous) are also read. Gate `of13EulerStationaryBed`.
- OpenFOAM 13 multiphaseEuler: the `wallBoiling` fvModel (Lavieville,
  phaseFraction, linear and cosine partitioning; LemmertChawla nucleation
  sites; TolubinskiKostanchuk departure diameter; KocamustafaogullariIshii
  departure frequency; other models are refused by name), `alphatBoilingWallFunction` for both phases,
  `multiphaseExternalTemperature` walls, `LopezDeBertodano` turbulent
  dispersion, tabulated thermophysical properties (`rhoTabulated`,
  `hTabulated`, `tabulated` transport) and a `function1` saturation
  temperature. The wallBoilingIATE tutorial now runs with OpenFOAM 13's
  algorithm (restart over 20 steps within 1e-5 of OpenFOAM 13). New gate
  `of13EulerWallBoiling`.
- OpenFOAM 13 multiphaseEuler reads the phases' `thermophysicalTransport.<phase>`
  files (Fourier, eddyDiffusivity with Prt: the temperature-gradient heat
  flux with OpenFOAM's implicit correction).
- OpenFOAM 13 multiphaseEuler: phase change into a turbulence field that
  only one phase has (a laminar liquid under a kEpsilon gas) takes the
  field's `sources` entry (uniformInletOutlet, uniformFixedValue,
  internal). bubbleColumnEvaporatingReacting now runs with OpenFOAM 13's
  algorithm (1e-9 over 5 steps with upwind and tight solvers).
- `vela foamDictionary` in OpenFOAM 13 cases takes `-writePrecision` and,
  without `-expand`, keeps `$variables`, `#calc` and an `#include` of a file
  not written yet as written when it prints or rewrites an entry, as
  OpenFOAM 13 does. The engine2Valve2D Allmesh now builds the same meshes as
  OpenFOAM 13 with only Vela.
- `vela foamDictionary -dict -merge <file>` merges a file's entries into a dictionary as OpenFOAM 13 does. Sub-dictionaries merge recursively, and a `~name` entry removes `name`. OpenFOAM 13's `foamMergeCase` script uses this to build variant tutorials such as `damBreakFine`.
- `vela foamDictionary -quiet` (OpenFOAM 13): no output, only the exit status, as OpenFOAM 13's tutorial scripts use it to find a case's solver.
- `vela foamDictionary -rename` renames keywords as OpenFOAM 13 does, in the list form (`"a/b=new, c/d=other"`) and with `-entry`; the entry keeps its place in the dictionary. OpenFOAM 13's `engine2Valve2D` mesh script uses it to rename patches.
- The OpenFOAM 13 `interfaceHeight` function object runs in decomposed cases (each processor samples its part of the line; cellPoint values on processor-shared points are those of the undecomposed case), as in the forcedUpstreamWave and wave tutorials.
- The OpenFOAM 13 `layerAverage` function object runs in decomposed cases (layers are followed across processor faces) and writes at the start time as OpenFOAM 13 does.
- Molecular dynamics (`mdFoam`, `mdEquilibrationFoam`, `mdInitialise`) in
  decomposed runs: molecules move across processor patches, the molecules of
  other processors' cells within the cut-off are referred into the force sum
  and the overlap removal, and the step summaries are summed over all
  processors. On OpenFOAM 13's nanoNozzle (4 processors) the clouds agree
  with OpenFOAM 13's decomposed run to 1e-13. decomposePar and
  reconstructPar split and join OpenFOAM 13 clouds (barycentric `positions`,
  kept in the cloud's order).
- `vela blockMesh`: OpenFOAM 13 `mergePatchPairs` for patches whose faces coincide (multiphaseEuler LBend, and OpenFOAM 14's condenser). The merged mesh has OpenFOAM 13's geometry: the same points and every face with the same points in the same order. Merging faces that do not coincide needs OpenFOAM's general patch intersection and is refused.
- OpenFOAM 13 `multiValveEngineState`, `stopAtTimeStep` and `checkMesh` function objects (the last writes nothing in VelaCFD and says so), and OpenFOAM 13 function objects that write in crank-angle user time: `engine2Valve2D` and `kivaTest` run and match OpenFOAM 13.
- OpenFOAM 13's own multiphaseEuler algorithm: the phase-system alpha solve (sub-cycled MULES with the bounded predictor, the reference phase as 1 - the others on every face), momentum without the interfacial terms, a cell-based pressure corrector that eliminates drag and virtual mass implicitly (dragCorrection, VmDdtCorrection), OpenFOAM 13 blending (linear, segregated), and the energy and compressibility equations. Laminar cases with SchillerNaumann, segregated drag, constant virtual mass, RanzMarshall heat transfer, interface compression, surface tension, static or dynamic wall contact angles, MRF zones and the pressure reference of closed incompressible cases, such as the bubbleColumnLaminar, damBreak4phase and mixerVessel2DMRF tutorials, and cases with kOmegaSST or kOmegaSSTSato phase turbulence and the phaseTurbulenceStabilisation fvModel (with the turbulent heat flux), now follow OpenFOAM 13 rather than the older reactingMultiphaseEulerFoam steps; cases with other models still run the older steps with a notice that names the model. New CI gate `of13MultiphaseEuler`.
- OpenFOAM 13 multiphaseEuler: fvModels `massSource` with a `phase` (continuity, compressibility equation, momentum and energy sources from the fields' `sources` conditions), and the MULES `globalBounds` setting.
- OpenFOAM 13 multiphaseEuler: lift (constantCoefficient, Tomiyama, wallDamped with `zeroWallDist` and `zeroInNearWallCells`), Antal wall lubrication and Burns turbulent dispersion, as OpenFOAM 13's explicit force fluxes in the pressure corrector.
- OpenFOAM 13 multiphaseEuler on axisymmetric wedge meshes and the Grossetete tutorial: IshiiZuber drag, isothermal phases keep their alphat wall conditions as values, the kOmegaSST construction bound on phase omega, OpenFOAM 13's machine-epsilon SMALL in the ddt coupling coefficient, and wedge values of the momentum and force temporaries (gate case `wedge`).
- OpenFOAM 13 multiphaseEuler: per-phase kEpsilon (construction bound of epsilon), validated in the of13MultiphaseEuler gate (case keps).
- OpenFOAM 13 multiphaseEuler: mixtureKEpsilon (km and epsilonm read, epsilonmWallFunction, the liquid's model solving with the dispersed drag and virtual mass) and the LES continuousGasKEqn and NicenoKEqn, validated in the of13MultiphaseEuler gate (cases mixture and les).
- OpenFOAM 13 multiphaseEuler: phasePressure and implicitPhasePressure (the phase-pressure diffusion solved after each MULES correction), OpenFOAM 13's Ergun and WenYu drag (GidaspowErgunWenYu) and continuous blending, as in the fluidisedBedLaminar tutorial (gate case bed).
- OpenFOAM 13 multiphaseEuler: kineticTheory (granularViscosityModel and granularConductivityModel keywords, the phase's alphaMax, OpenFOAM 13's granular temperature equation and stress) with the Johnson-Jackson wall conditions, as in the fluidisedBed tutorial (gate case kt). The first step's mixture flux leaves out the reference phase, as OpenFOAM 13 does.
- OpenFOAM 13 multiphaseEuler with PIMPLE `faceMomentum yes` (the face pressure corrector, as in the LBend tutorial): face momentum equations without the time derivative, face drag from the interpolated dispersed fraction and drag coefficient, phase fluxes from the face systems and velocities reconstructed from them. Matches OpenFOAM 13 on LBend to 1e-10. Gate case `face` in of13MultiphaseEuler.
- OpenFOAM 13 IATE diameter model on the multiphaseEuler path (two phases): OpenFOAM 13's dilatation term and its turbulent break-up and random coalescence forms. bubbleColumnIATE matches OpenFOAM 13 to 4e-10 over 3 steps. Gate case `iate` in of13MultiphaseEuler.
- OpenFOAM 13 `MRFslip` wall condition (aeratedStirredTankMRF): the face cells' velocity in the MRF frame with its normal part removed. Gate case `mrfslip` in of13MultiphaseEuler.
- OpenFOAM 13 population balance on the multiphaseEuler path: velocityGroup phases with spherical size groups, AdachiStuartFokkink, LehrMilliesMewes and PrinceBlanch coalescence, LehrMilliesMewes binary breakup, Kusters breakup with Laakkonen daughters, gas expansion between groups, dilatation errors and `solveOnFinalIterOnly`. The `implicitPhasePressure` flux now carries the turbulent dispersion term, as in OpenFOAM 13. A reduced pipeBend matches OpenFOAM 13 to 1e-12 over 3 steps. Phase `massSource` fvModels inject size groups at the values the fields' `sources` give (groups made from `fDefault` take its sources). Gate cases `pb`, `pbLehr`, `pbPrince` and `pbMass` in of13MultiphaseEuler.
- OpenFOAM 13 multiphaseEuler phases can use RNGkEpsilon (OpenFOAM 13's (C1 - R) G epsilon/k source), and the SaffmanMei lift model. The full pipeBend tutorial matches OpenFOAM 13 to 3e-11 over two tight steps.
- OpenFOAM 13 population balances over several velocity groups (bubblePipe): size groups split across velocityGroup phases, the mass and momentum the coalescence, breakup and gas expansion move between the phases (the interface dmdtf and expansion tables), the lagged void fraction for LehrMilliesMewes, and the `alpha`, `d` and `U` of the population balance written. Isothermal, single-component, moving phases only. Also kOmegaSSTSato with more than two phases, the Wellek aspect ratio in the Tomiyama lift, the Poisson wall distance (`wallDist { method Poisson; }`), and OpenFOAM 13's default `corrected` snGrad when fvSchemes has no snGradSchemes. bubblePipe matches OpenFOAM 13 to 4e-10 in the phase fractions and 5e-10 in the velocities over 30 tight steps. Gate case `pbTwo` in of13MultiphaseEuler.
- OpenFOAM 13 titania (aerosol) models on the multiphaseEuler path: the `fractal` shape model (per-group surface-area-to-volume ratio kappa, with its transport equation, collision diameters and coalescence/breakup sources), `KochFriedlanderSintering`, `DahnekeInterpolation` coalescence, `aerosolDrag`, `timeScaleFiltered` drag and heat transfer, `constantNu` heat transfer, and `reactionDrivenPhaseChange` (a reacting phase's species turned into another phase, with the size groups' `distributionSizeGroup` and `uniformFixedValueSurfaceAreaVolumeRatio` sources). Three tight steps of titania from OpenFOAM 13's 0.2 s state match to 2e-10 where the particle fraction is above 1e-10; in near-empty cells the gap stays within OpenFOAM 13's own drift under a 1e-12 nudge.
- Gate `of13EulerTitania`: a reduced reacting titania channel (six fractal groups, reaction-driven particle formation, sintering, Dahneke coalescence) against stored OpenFOAM 13 results, with must-fail controls on the reaction rate and the sintering temperature.
- OpenFOAM 13 `populationBalanceSizeDistribution` function object: every function type (number, volume or area; concentration or density), coordinate (volume, area, diameter, projected-area diameter) and weight, with normalising, log-transformed classes, all coordinates, and all-mesh, named or box/sphere/cylinder cell zones, written as OpenFOAM 13's raw sets.
- `writeObjects` writes OpenFOAM 13's cached reaction-driven phase-change rates (`cacheTemporaryObjects`, `<model>:mDot_<specie>`) as `tmp<name>`, as OpenFOAM 13 does.
- OpenFOAM 13 multiphaseEuler surface growth (titaniaSynthesisSurface): `irreversiblePhaseSurfaceArrhenius` reactions (rate times the phase's area per unit volume), the `interfacialGrowthSizeGroup` size-group source and the `ParkRogakSurfaceAreaVolumeRatio` and `interfacialGrowthSurfaceAreaVolumeRatio` surface-area sources, gated against OpenFOAM 13 in of13EulerTitania.
- OpenFOAM 13 multiphaseEuler pipeBend: alpha `nSubCycles` given as a function of the Courant number (e.g. `polynomial (0 3)`), implicitPhasePressure together with turbulent dispersion, and the `box (min) (max)` cellZone form in populationBalanceSizeDistribution; gate case `ipptd` in of13MultiphaseEuler.
- OpenFOAM 13 multiphaseEuler hydrofoil: the `multiphaseEuler::cavitation` fvModel (Kunz, constant pSat, the interface's phase order), `limitPressure` with a `max`, the `compressible::alphatJayatillekeWallFunction` thermal wall function on Euler phases, `yPlus` with `phase`, and the `patchCutLayerAverage` function object (slab averages along a direction); gate case `cav` in of13MultiphaseEuler.
- OpenFOAM 13 multiphaseEuler on moving meshes (mixerVessel2D): solid-body motion with non-conformal couples restitched at each move, the phase face velocities `Uf.<phase>`, `correctPhi` (the compressible pcorr equation with the mesh's divergence), the mesh flux in the momentum, alpha and compressibility terms, and `constant/pRef`; gated against OpenFOAM 13 in of13EulerMovingMesh.
- OpenFOAM 13's `phaseMap` function for multiphaseEuler cases (damBreak4phase, mixerVessel2D, mixerVessel2DMRF): writes `alpha.map`, each phase's index weighted by its fraction.
- `foamPostProcess -region <name>` (OpenFOAM 13): functions on a region's mesh and fields, the graphs and surfaces written to `postProcessing/<region>/<name>` as OpenFOAM 13 does (CHT wallBoiling).
- `foamPostProcess -solver multiphaseEuler` with OpenFOAM 13's `populationBalanceSetSizeDistribution` (fixedValue and multiFixedValue distributions, from a file or inline), serial or `-parallel` (pipeBend): writes the velocity group's size fractions as OpenFOAM 13 does.
- `vela refineMesh` on OpenFOAM 13 cases supports `hexRef8 yes` (2:1-consistent hexRef8 refinement that writes cellLevel, pointLevel, level0Edge and refinementHistory), also on meshes with cyclic patches (faces ordered and coupled mid points synced as OpenFOAM 13 does). The pipeCyclic tutorial's mesh is now identical to OpenFOAM 13's, and its edge statistics count each coupled edge once.
- OpenFOAM 13 `sets` function objects (`lineCell`, `lineFace`,
  `lineCellFace`, with `cell` or `cellPoint` interpolation) run decomposed,
  as OpenFOAM 13 does. Each line is tracked across processor patches, point
  values at processor boundaries sum every processor's contributions, and
  the master writes the samples sorted by segment and distance. The sets
  are also written at the start time, as OpenFOAM 13 does. `lineUniform`
  and `cellPointFace` are still refused in decomposed runs. With this, the
  titaniaSynthesisSurface tutorial runs on 4 processors. Gate
  `of13SetsDecomposed`.
- `vela surfaceFeatures` (OpenFOAM 13/14 dialect) supports `geometricTestOnly`, `verboseObj` (all the extendedEdgeMesh component files), `closeness { pointCloseness yes; }` (internal and external point closeness, which snappyHexMesh's insideSpan/outsideSpan read) and `writeVTK`. The snappyHexMesh pipe tutorial now meshes identically to OpenFOAM 13 with only Vela.
- OpenFOAM 13/14 `timeStep` function object (`#includeFunc timeStep`): `postProcessing/timeStep/<time>/timeStep.dat` with the time step of every step, from the start time on, as OpenFOAM 13 writes it.
- `turbulentInlet` runs in decomposed cases. Each process draws from its own generator, as OpenFOAM does. In OpenFOAM 13 cases the seed is offset per process, as OpenFOAM 13's generator does, so decomposed runs such as `multiRegion/film/rivuletBox` follow OpenFOAM 13's own decomposed run.
- `decomposePar` with `method manual` reads a region's `dataFile` from `constant/<region>`. A controlDict with `regionSolvers` is recognised as an OpenFOAM 13 case.
- OpenFOAM 13 tutorials run from their own Allrun with only VelaCFD: `#codeStream` in blockMeshDict and other dictionaries (typed `$<type>name` and `file!key` lookups, `dict` in the code, more of OpenFOAM's field and dictionary classes in coded code), coded function objects that write a field to `constant/` (blockedChannel's generateAlphas), `potentialFoam` reading `U.orig` in `foamRun` cases, `foamDictionary -output <file>`, and `particleTracks` with OpenFOAM 13's `system/particleTracksDict`, barycentric cloud positions and the raw `VTK/tracks.xy` output, and `steadyParticleTracks` with `system/steadyParticleTracksDict`.
- OpenFOAM 13 forms of `surfaceTransformPoints "<transformations>" <input> <output>` (STL or OBJ out) and of `createBaffles -dict <name>` (a bare name is read from `system/`); a baffle whose neighbour repeats the owner's patch settings now warns, as OpenFOAM 13 does, instead of stopping.
- `foamPostProcess -solver <module>` in OpenFOAM 13 cases runs the function objects with the solver module's fields, as `foamRun -postProcess` (roomResidenceTime's age step); OpenFOAM 13's executeAtStart no longer runs a function object twice under `-postProcess`.
- OpenFOAM 14 `blockMesh` sweep faces (`sweep (a b c d) <rotation fraction>`); OpenFOAM 14 `#calc` values kept to the last digit, and `#neg` negating the value written at the stream precision, as OpenFOAM does.
- OpenFOAM 14's `coded` field function, for internal fields and for
  `functionalFixedValue` patches: `evaluate` sets `field` from the cell
  or face centres `C` and the time `t`, using OpenFOAM 14's named
  dimensions (`velocity(1, 0, 0)`, `rate(2, 0, 0)`, ...). Dimensions are
  not checked. incompressibleFluid/pipeCyclic now sets up its swirl with
  only VelaCFD.
- OpenFOAM 14 dictionaries: `#codeDict` (code that sets the entries of `dict`, which become entries of the enclosing dictionary) and `#codeBlock`/`#endCodeBlock`.
- `vela createZones`: OpenFOAM 14's top-level `print;` generator (zone sizes in the log), and plane zones and `cellFaces` selections across translational cyclic patches, as OpenFOAM 13/14 do. trayedPipe (OpenFOAM 13 and 14) and OpenFOAM 14's filter now mesh with only Vela, identically to OpenFOAM.
- OpenFOAM 14 cases: utilities that rewrite fields (decomposePar and others) evaluate `pressureInletOutletVelocity` patches given without a value, as OpenFOAM 14 does, and write its `tangentialVelocity` entry the way OpenFOAM 14 does. The OpenFOAM 14 condenser tutorial now gets past decomposePar.
- OpenFOAM 14 mesh points keep a writePrecision above 15 digits (OpenFOAM 14 writes at least full precision, not exactly 15).
- OpenFOAM 13 and 14 cases: `refineMesh` takes `-region` and `hexRef8 yes`, refining each zone in turn with 2:1 refinement kept across levels, and writes cellLevel, pointLevel, level0Edge and refinementHistory as OpenFOAM does. `createZones` and `refineMesh` take the `hemisphere` zone, and OpenFOAM 14 `blockMesh` reads `units [mm]`. The solid mesh of the OpenFOAM 14 hotWire tutorial is identical to OpenFOAM 14's.
- `vela decomposePar` decomposes OpenFOAM 14's new Lagrangian clouds (`<time>/Lagrangian/<cloud>`) before any particles exist: each processor gets empty particle lists, the boundary conditions spelled out for its patches (processor patches as `processor`) and the cloud's sources. Clouds that already hold particles are refused.
- OpenFOAM 14's atmospheric boundary layer field functions (`atmosphericBoundaryLayerVelocity`, `...TurbulentKineticEnergy`, `...TurbulentEpsilon`) set internal fields, patch values of those patch types, and freestream values, from `constant/atmosphericBoundaryLayerProperties` (constant `z0` and `zGround` only).
- In OpenFOAM 13/14 cases, `decomposePar` evaluates a `flowRateInletVelocity` without a `value` as OpenFOAM's constructor does, including `meanVelocity` inlets. stackPlume's mesh and utility steps now run with only Vela.
- OpenFOAM 14's `surfaces` field function, for internal fields and for
  `functionalFixedValue` patches: spheres, finite cylinders, boxes and
  planes, blended in turn by the fraction of each cell (or patch face)
  inside them, measured as OpenFOAM 14 measures cut cells. depthCharge3D
  and incompressibleFluid/ballValve now set up their fields with only
  VelaCFD. A decomposed `functionalFixedValue` patch (written as values)
  reads back.
- OpenFOAM 14 mesh and utility steps run with only Vela: decomposePar reads method coefficients from a `<method>` sub-dictionary, mirrorMesh takes a plane without `planeType`, splitMeshRegions takes `-cellZones all` or a zone list and `-defaultRegion` (one region per zone, as OpenFOAM 14 splits), and decomposePar, createBaffles and createNonConformalCouples evaluate a pressureInletOutletVelocity without a value. Written files follow OpenFOAM 14: mesh points at full precision, cellToRegion as an internal field, error patches without a group, and the zero tangential velocity.
- splitMeshRegions in OpenFOAM 13 and 14 cases writes the mappedWall interfaces in the Foundation's form (neighbourRegion, neighbourPatch, groups wall and mapped).
- OpenFOAM 14 `waveAlpha`/`waveVelocity` field functions and patches in `decomposePar`, processor files at OpenFOAM 14's precision and without processor groups, `mirrorMesh` on meshes with zones, and `splitMeshRegions`' OpenFOAM 14 file set; checked by the new `foundation14MeshSteps` gate.
- `polyHexcoreMesh`: `layerControls { mitreEdges true; }` (opt-in) keeps sharp edges in the offset surface that layers grow from, so wall layers no longer chamfer building corners. A 28 m box comes within 2% of snappyHexMesh's layered drag (was 10% low), and windAroundBuildings with 3 layers runs in Vela and OpenFOAM without `minFaceWeight`, at 910k N (snappyHexMesh 935k). With it, a corner point whose layer column is refused stays on the real surface instead of going back onto the offset one.
- `vela polyHexcoreMesh`: `refinement { skewRefinement { levels 4; } }` refines the cubes next to cells left with a skewed face (often parts smaller than the cubes, such as blade tips) and redoes the cut, up to `levels` times. On the tutorial surfaces that kept skewed faces it clears them for under 1% more cells; on the tutorials it lets both propeller cases and LES motorBike pass checkMesh. Off by default (it can mesh several times slower); the mesher prints a note naming it when the finished mesh has skewed faces.
- `vela postProcess -func <name>` runs v2412's `cellDecomposer` function object (`decomposeType faceCentre`, `selectionMode all`, no fields) on a case without time directories, as v2412 does after its fallback to `constant`: every cell split into tets around its cell and face centres, written as the region `mapRegion` with the dummy `system/<region>/fv*` files. The postProcess step of `mesh/polyDualMesh/missingCorner` is now identical to v2412.
- `vela refineMesh` cuts through vertices and retries bad cuts the way
  OpenFOAM v2412's refinementIterator does (dropped loops warned about and
  cut again on the refined mesh, `refinedCells` in v2412's hash order):
  every step of the v2412 `refineFieldDirs` tutorial now matches v2412,
  logs included. Gate `refineMesh2412` has two new sheared-block cases.
- `vela renumberMesh -parallel` on OpenFOAM v2412 cases (it was refused): v2412's log with the mesh size and profile summed and the band the largest over the processors, "Finalising parallel run", and the processor addressing in v2412's written form. Gate renumberMesh2412 has a new "parallel" case (2 processors, binary) against stored v2412 output.
- v2412 processor patches without a value (v2412's `setConstraintTypes`) take the patch internal field, as v2412's processorFvPatchField does (gate case "parallelNoValue"). The coarsened lumpedPointMotion bridge mesh chain (snappyHexMesh -parallel, renumberMesh -parallel) is identical to v2412's serial route up to the lumpedPointDisplacement point fields.
- `vela snappyHexMesh -parallel` meshes a decomposed case with the serial
  mesher and writes the mesh back decomposed with the case's
  decomposeParDict (a notice says the mesh is the serial one, not
  OpenFOAM's decomposed mesh). `vela topoSet`, `checkMesh` and
  `patchSummary` accept `-parallel` per processor mesh. The v2412
  tutorials that run snappyHexMesh in parallel (motorBike, gap_detection,
  ...) now run with Vela's utilities. Gate `snappyHexMeshParallel`.
- `vela snappyHexMesh -parallel` also works without `-overwrite` and with
  `-fileHandler collated`, and `vela reconstructParMesh` reads v2412
  collated processor data (v2412 sphere_gapClosure runs through its
  collated Allrun).
- Collated processor data keeps global objects (hexRef8's `level0Edge`) as
  one plain file, as v2412 does, and `-opt-switch maxThreadFileBufferSize=`
  / `maxMasterFileBufferSize=` are accepted (they only change write
  buffering). Both v2412 iglooWithFridges tutorials run their collated
  parallel snappyHexMesh with processor meshes identical to the serial route.
- `snappyHexMesh -profiling` is accepted (no timing report), and with
  `-parallel` a ptscotch `-decomposeParDict` falls back to the case's
  `system/decomposeParDict`: v2412 pisoFoam/LES/motorBike's processor
  meshes are identical to the serial route.
- `vela snappyHexMesh` on OpenFOAM v2412 cases: spheroids (`radius (a b c)`),
  `type collection` with `rotation none` transforms, and the layer shrinker
  `displacementLaplacian` with `inverseDistance` now uses v2412's wall
  distance (the faces of the patches not listed take their cell's distance).
  iglooWithFridgesDirectionalRefinement's mesh is identical to v2412's.
- `vela snappyHexMesh` on OpenFOAM v2412 cases now runs `strictRegionSnap` (each surface region's patch points snap to that region only, then its slave patch) and `nRelaxedIter` (layer iterations from then on check the `relaxed` mesh-quality dictionary), as v2412 does. The snap stage and layers of mesh/snappyHexMesh/airfoilWithLayers match v2412 exactly after one feature-snap iteration; over the tutorial's ten iterations, round-off differences grow to about 1e-5 m. The snappyHexMesh2412 gate gains the case "strict".
- `vela snappyHexMesh` reads v2412's `curvatureLevel` on refinement
  surfaces and their regions. As in v2412, each triangle's level comes from
  the measured surface curvature, which is zeroed around sharp edges and
  above the ignore level. Small-feature refinement then refines the cells
  that hold triangle centres, using v2412's cell-tree search. The
  block_with_curvature tutorial now gives v2412's mesh and log exactly.
- `vela snappyHexMesh` on OpenFOAM v2412 cases now runs snap face splitting (`nFaceSplitInterval`, with `concaveAngle` and `minAreaRatio`), which it used to refuse: on a split iteration the feature snap leaves mesh edges free, faces whose attracted points lie across a diagonal are split there, splits next to faces that fail the mesh checks are undone, and the snap carries on on the new mesh, as v2412 does. An `overset` patch that blockMesh wrote generically is read as an overset patch, as v2412's snappyHexMesh does. The rigidBodyHull overset-1 mesh and log are now identical to v2412's.
- `vela snappyHexMesh` supports OpenFOAM v2412's `nSmoothInternal` snap control: in the first patch smoothing iterations, the points between refinement levels move to the average centre of their cells. The `rigidBodyHull/overset-2` mesh and log now match v2412 when meshed serially.
- pimpleFoam runs OpenFOAM v2412's `dynamicMotionSolverFvMeshAMI` (the mixerVesselAMI2D-topologyChange tutorial): the cyclicAMI faces are split 1-to-1 at every mesh update, with v2412's face areas, cell geometry, mesh fluxes and face velocity (gate `amiTopology2412`).
- Decomposed runs of OpenFOAM v2412's `dynamicMotionSolverFvMeshAMI` (split cyclicAMI faces with partners on other processors), and `vela reconstructPar` for them (the split processor meshes put together as a serial run splits them); gate `amiTopology2412` adds a reconstructed 2-processor case.
- `vela decomposePar` on OpenFOAM v2412 cases takes the `geometric`
  decomposition constraint (surface, box, sphere and cylinder selections,
  `grow`) and `preserveBaffles`, splitting the constrained regions with
  Scotch as v2412 does, and the `-dry-run` option, which writes v2412's
  report and `cellDist.vtu`. `vela foamToVTK` on a v2412 case with no time
  directories selects `constant`, as v2412 does. The
  decompositionConstraints/geometric tutorial now gives v2412's files.
- The OpenFOAM v2412 `foamReport` function object: a text template filled
  at every write with the built-in run, time and mesh values and the
  `fileRegEx`, `dictionaryValue`, `environmentVariable`, `userValue` and
  `functionObjectValue` substitutions, written to
  `postProcessing/<name>/<time>/<name>.<extension>` as v2412 writes it.
- OpenFOAM v2412 `useImplicit true` on cyclicAMI patches of a scalar field (the implicitAMI tutorial): the equation is solved as one matrix with a face for every AMI overlap, as v2412's lduPrimitiveMeshAssembly does, and the flux on the target side is taken from those faces. Matches v2412 to round-off. Decomposed runs, GAMG, non-symmetric equations and vector fields are refused by name for now.
- `vela mapFields` without `-consistent` on v2412 cases maps `patchMap` patches (the nearest source patch face per target face) and finds a relative source case from the working directory, as OpenFOAM: the cavityClipped tutorial now runs from its own Allrun.
- `vela snappyHexMesh` meshes v2412's `type castellatedBufferLayer`: the castellation merges free-standing baffles across patches and erodes non-manifold faceZone faces, and before snapping one layer of cells goes inside the mesh on the faceZone patches and on every surface region with `addBufferLayers` (default on): the faceZone points are duplicated per side and merged back, and the layer is inflated by `displacementPointSmoothing` with the laplacian point smoother. The layer shrinker `meshShrinker displacementMotionSolver` also takes `solver displacementPointSmoothing` (laplacian point smoother). The rotated_block and sphere_multiRegion tutorials are identical to v2412. `castellatedBufferLayer2` is refused.
- `vela snappyHexMesh` on v2412 reads `insidePoints` (a list) on refinement surfaces with `cellZoneInside insidePoint`; the insidePoints tutorial meshed serially is identical to v2412.
- `vela snappyHexMesh` on v2412 closes leaks between `locationInMesh` and `locationsOutsideMesh` with `useLeakClosure` (holeToFace: the closure faces take the regions of the nearest surface faces, their points are frozen in a `frozenPoints` pointZone that the snap keeps, the faces are written to `postProcessing/<time>/unnamedClosureFaces.vtp`), and writes the leak path the v2412 way (edge-connected wall faces, walks that avoid earlier paths, the `ensight` coordSet layout). The motorBike_leakDetection tutorial meshed serially is identical to v2412.
- OpenFOAM v2412 `vtkWrite` with `regions` in multi-region cases (chtMultiRegionFoam): each selected region writes to `postProcessing/<name>/<region>`, with the `<case>-regions` files and series that gather them all, matching v2412's files. Region and patch patterns accept OpenFOAM's case-insensitive `(?i)` prefix.
- A v2412 case now reads without an OpenFOAM installation: Vela carries its own copies of the `#includeEtc` files and `#includeFunc` templates that v2412 tutorials use (meshQualityDict, snappyHexMeshDict.cfg, solverInfo, probes, singleGraph, streamlines, scalarTransport, parallel profiling, runTimePostPro), checked against v2412's `foamDictionary -expand`.
- OpenFOAM v2412 `omegaWallFunction` `blending` (stepwise, binomial with exponent `n`, max, exponential, tanh) for v2412 cases; before, the entries were ignored and the v1912 blended form used. Gate `omegaBlending2412`.
- OpenFOAM v2412 `turbulentDigitalFilterInlet` (the v2412 rewrite: virtual
  patch with area-weighted mapping, `kernelType`, `fsm`) and v2412
  `mappedFile` mean/R/U/L entries for it and for `turbulentDFSEMInlet`. The
  v2412 planeChannel LES setups DFM, FSM and DFSEM now run and match v2412.
- `propellerInfo` function object (OpenFOAM v2412, used by the v2412
  propeller tutorial): open-water coefficients J, KT, 10 KQ and eta0 in
  `propellerPerformance.dat`, and at write times the velocity on a sample
  disk as `wake.dat`, `axialWake.dat` and a vtk disk surface, with URef a
  Function1 or the object's own disk-mean axial velocity
  (`functionObjectValue`). Matches v2412 on the propeller tutorial and on
  the new `propellerInfo2412` gate. `rotationMode MRF` is refused by name.
- OpenFOAM v2412 `SpalartAllmarasDDES` `shielding ZDES2020` (with `Cd3`, `Cd4`, `betaZDES` and `usefP2`): the shielding function lowered by the nuTilda- and vorticity-gradient terms along the wall normal, using the `exactDistance` wall normals (`nRequired yes`); `turbulenceFields` writes it as `fd`, patch values included.
- OpenFOAM v2412 `DEShybrid` nut limiter (the optional value after `OmegaLim`, GAM extension) and the v2412 `blendingFactor` function object of a `DEShybrid` scheme (the cell minimum of the face factor, with its `tolerance` and scheme counts).
- `log`, `pow` (OpenFOAM v2412 and later) and `relativeVelocity` (v2606) function objects in ESI cases: `log` clips at `clip` before the logarithm, both take `scale` and `offset`, and `relativeVelocity` subtracts the frame velocity in MRF zones or in specified zones (by name or regular expression, speeds as `omega`, `rpm` or `n`) on a zero, copied or specified background.
- CourantNo and PecletNo read `rho` and `field` without a notice in incompressible runs, as OpenFOAM does; fieldAverage notes `restartOnRestart` only when there is a stored average for it to ignore.
- `renumberMesh -parallel` in OpenFOAM 13/14 cases, as they do it: band and profile over all processors, the processor decomposition maps logged as renumbered and then left out of the mesh directory. OpenFOAM 14 processor patches read back from a boundary file are written in the processor group.
- OpenFOAM v2606 immersed moving bodies on liquid films:
  `kinematicThinFilmIBM` films (velocityFilmShell walls) read
  `constant/regionFaIBMProperties` and force the film velocity on and next
  to closed moving surfaces (wipers), with v2606's direct or inverse-distance
  stencils. v2606's integrable `sine`/`cosine` Function1s drive
  `rotatingMotion`. The windshield tutorial matches v2606; gate
  `filmIbmV2606`.
- OpenFOAM v2606 multi-material solids: solidFoam runs `pureZoneMixture`
  (one set of solid properties per cellZone, `none` for unzoned cells) with
  v2606's corrected energy equation (harmonic face conductivities, the
  explicit kappa grad T term), isotropic or anisotropic (`constAnIso`)
  transport, and `externalWallHeatFluxTemperature` walls with
  `kappaMethod directionalSolidThermo`. The multiSolidWithAnisoConduction
  tutorial matches v2606; gate `v2606MultiSolidAniso`.

### Changed

- CPU builds now use OpenFOAM's natural cell order for the `DIC` and `DILU` preconditioners and for `GaussSeidel`/`symGaussSeidel` smoothing of matrices below 25,000 cells (`VELA_NATURAL_DIC_CELLS` moves the limit; larger matrices keep the faster threaded multicolour order). Iteration counts follow OpenFOAM's there, and a colour-order divergence on the refined rhoPimpleFoam cavity is gone. `VELA_NATURAL_DIC=1` or `0` forces one order for every size. GPU builds are unchanged.
- `vela decomposePar` on OpenFOAM v2412 cases no longer refuses a stale `cellLevel` or `pointLevel` (fewer entries than the mesh, as `mergeMeshes` leaves them). v2412 decomposes such a file past its end, so its processor copies hold whatever memory follows the list; Vela leaves them out with a notice and decomposes the rest. The rigidBodyHull background case now decomposes like v2412.
- In decomposed runs the wallBoundedStreamLine function object now gives an "ignored" notice and writes nothing, instead of stopping the run (tracks across processor boundaries are not ported). Solvers also accept `-decomposeParDict <file>`, which OpenFOAM's tutorial scripts pass to parallel runs. OpenFOAM v2412's simpleFoam/motorBike Allrun now runs end to end.
- Documentation brought up to date with 0.9: the roadmap now says where things
  stand and what comes next instead of listing finished work as planned, the
  README covers OpenFOAM v14 and VelaCFD's own meshers, the install page lists
  what was tested for 0.9.0, and the release steps cover the packages, the
  Windows check and the milestone hand-over.
- Files written in OpenFOAM 13/14 cases open with a seven-line VelaCFD comment box, as long as OpenFOAM's, so tutorial scripts that cut files by line number work (shockFluid/biconic25-55Run35 keeps the first 17 lines of points).
- GAMG's DIC smoother on CPU builds sizes the finest level's blocks to hold the mesh's widest Cuthill-McKee front (doubling from 1024 cells, at most a sixteenth of the mesh) on every mesh, not only on meshes in the locality order. On large 3-D meshes 1024-cell blocks dropped the couplings between fronts: v2412 DTCHull (846k cells) takes 78 pressure V-cycles in its first 3 steps instead of 317 (OpenFOAM v2412: 72), planeChannel (2.7M cells) 98 instead of 103. 2-D and small 3-D meshes are unchanged.
- GAMG's locality order also recognises scattered numbering on 3-D meshes: a level counts as scattered when over half its faces cross 1024-cell runs and 1.4 times as many as along a Cuthill-McKee order (was 2 times; on 3-D meshes even a good order crosses many runs). OpenFOAM 14's wave3D (3.2M cells after `refineMesh`) now gets it: its first step takes 155 pressure V-cycles instead of 202 (OpenFOAM 14: 87). Well-numbered 3-D meshes score at most 1.27 and are unchanged.
- CPU builds: GAMG's locality order (`VELA_GAMG_LOCAL_ORDER=1`) is now on by default. It only acts on levels whose cell numbering scatters neighbours, such as `refineMesh` and `extrudeMesh` meshes; well-numbered meshes give byte-identical results. On the OpenFOAM 13 wave tutorial it cuts GAMG V-cycles about 3x and the run time about 2x, serial and decomposed. `VELA_GAMG_LOCAL_ORDER=0` turns it off. GPU builds keep it opt-in.
- PCG, PPCG and PPCR are now refused for an equation with an asymmetric matrix, such as one with a convection term (for example a radiation intensity or energy equation), as OpenFOAM refuses them. Before, Vela ran the solve and the result could diverge later. One case: solarBeamWithTrees with PCG for `Ii` ended in a failed temperature inversion.
- OpenFOAM v2606 kEpsilon `twoLayerTreatment true` is refused by name (it was ignored).
- `vela snappyHexMesh -parallel` now meshes the case's own undecomposed mesh when the processors are its decomposition (before, it merged the processor meshes first, which can reorder cells), keeps the new processor addressing and writes the serial mesh to the undecomposed case too, so `redistributePar -reconstruct`, `reconstructPar` and serial tools afterwards see the mesh the processors hold. The rigidBodyHull overset-2 parallel mesh chain (snappyHexMesh, redistributePar -reconstruct, renumberMesh) is now identical to v2412's serial route.

### Fixed

- AMI weights stop with an error instead of hanging when the neighbour patch's faces cannot be mapped to this side.
- `AMIWeights` reads `writeToFile` and `useUserTime`, and `Q` in v2412 cases reads its velocity name
  from `field` (v1912: `U`).
- CI: the CUDA compile-only jobs get 120 minutes (a cold CUDA 12.9 build now takes up to 75), and the GPU comparison installs OpenFOAM 13 from an http apt source, since dl.openfoam.org redirects its packages to http. The packages are still checked against OpenFOAM's signing key.
- A decomposed restart with Crank-Nicolson now uses the `ddt0(<field>)` it reads. Before, the read values were dropped at the first step (the array lacked the ghost slots) and the run continued as if no scheme state had been written (5e-2 off OpenFOAM's restart).
- `decomposePar` (and the other utilities that rewrite field files) keeps the `gradient` and `value` of a `fixedFluxPressure` patch when the file has both, as OpenFOAM reads them. Before, they were reset to a zero gradient and the patch-internal value, so a decomposed restart of a buoyant case started from a different pressure boundary (hotRoom 2e-2 off).
- A decomposed restart of a moving mesh now starts from the right state. `decomposePar` hands each processor its part of `V0` in v2412 cases, which it skipped before. The restart keeps that `V0` with the ghost cells, where before it was zeroed at the first move. Fluxes (`phi`, `meshPhi`, `phi_0`) are now written `oriented`, as OpenFOAM writes them, so `decomposePar` negates them on the processor faces that change side. A decomposed Crank-Nicolson restart of movingCone was 1e-2 off and a backward one diverged.
- PBiCG on decomposed meshes, and on meshes with cyclic patches, used to switch silently to PBiCGStab. It is now real PBiCG: the transposed products cross the interfaces using the neighbour row's coefficient, as OpenFOAM does. With loose tolerances the switch had changed results (cavity on 4 processors: U 2e-5 off; now 1e-15).
- `cellMDLimited` and `faceMDLimited` gradients on decomposed meshes now take each cell's faces in OpenFOAM's order, with processor faces after the boundary faces. The limited gradient depends on that order, and k was 2e-4 off v2412's decomposed run (TJunction); it now matches to 1e-8.
- Decomposed moving-mesh runs now write `V0` without the ghost cells (it had extra entries, which broke restarts with backward time schemes).
- The `blendingFactor` function object now reports the `DEShybrid` blending
  factor (it wrote 0 before): the minimum face factor of each cell, as
  1 - minimum over the internal faces in v1912 cases and as the minimum
  over all faces (boundary faces from the patch values) in v2412 cases,
  with the scheme 1 / scheme 2 / blended cell counts. Gate
  `desBlendingFactor`.
- `vela extrudeMesh` on OpenFOAM v2412 cases extrudes next to cyclicAMI and cyclicACMI patches (side faces go to the AMI patch; only cyclic and processor patches are refused, where v2412 aborts). Side faces take their faceZone flip as v2412 sets it: the source face's flip measured against the mesh edge from its lower point label, then inverted. mesh/moveDynamicMesh/relativeMotion's extrusion now gives v2412's mesh, and the extrudeMesh2412 gate gains the case "zones".
- OpenFOAM 13 cases: cell-to-point interpolation at points on both a wall and a cyclic patch now sums the values from both sides of the cyclic, as OpenFOAM 13's volPointInterpolation does. Vela kept only this side, which put the `pointLinear` gradient off by 5% in the corner cells. This also applies to function objects that interpolate to points. v1912 cases are unchanged.
- OpenFOAM 13/14 `flowRateInletVelocity` with a `profile` (laminarBL, turbulentBL, any Function1) now runs decomposed: the wall distance over the inlet is computed on the whole patch, gathered in decomposePar's global numbering, which is OpenFOAM's undecomposed result. It was refused before (fluid/angledDuct on 2 processors now matches OpenFOAM's decomposed run within OpenFOAM's own serial-to-decomposed spread).
- OpenFOAM 13/14 `decomposePar` of a `flowRateInletVelocity` with a `profile` and no `value` now writes the profiled inlet values, as OpenFOAM's decomposePar does; Vela wrote the flat mean velocity, so decomposed runs started from a different inlet (angledDuct 1e-7 off OpenFOAM's decomposed run, now 3e-11).
- In OpenFOAM 13 and 14 cases, `#calc` gets each `$variable` with all of
  its digits, as OpenFOAM does. Before, it got them at the write precision,
  so pipeCyclic's mesh (`halfAngle 45 [deg]`) was off by 1e-8.
- refineMesh across a rotational cyclic uses the patch's stated rotation
  and OpenFOAM's default match tolerance.
- Cases that OpenFOAM refuses are now refused by Vela too, instead of running: a bounded (`...01`) limited scheme on a non-scalar field (OpenFOAM builds those for scalars only), and, for OpenFOAM 13 and 14 cases, `nutUBlendedWallFunction` (not an OpenFOAM 13 or 14 condition) and a wall-distance turbulence model (kOmegaSST, SpalartAllmaras, kkLOmega, kL) without `wallDist` in `fvSchemes`. Found by the OpenFOAM 13 settings sweep.
- Function objects that write tables now read OpenFOAM's writeFile options in their own dictionary: `writePrecision` (the digits of that object's tables, instead of always the controlDict's), `writeToFile` (false writes no tables) and `useUserTime`. Several v2412 tutorials set them (the pimpleFoam propeller, planeChannel and surfaceMountedCube, the pisoFoam cavity function objects).
- Natural-order `GaussSeidel`/`symGaussSeidel` smoothing (the CPU default
  below 25k cells, or `VELA_NATURAL_DIC=1`) now takes the neighbour values
  across cyclic, AMI and processor patches from the start of each sweep, as
  OpenFOAM does, and fills processor halos once per symmetric sweep. Before,
  it used values already updated in the same sweep, so it could converge in
  fewer sweeps than OpenFOAM and stop at a different solution. On v2412
  decayIsoTurb the first U solve now matches v2412 exactly (2 sweeps, final
  residual 7.81e-8); before, Vela stopped after 1 sweep at 5.2e-6.
- `makeFaMesh` (v2412 and later layout) matches `polyMeshPatches` against
  patch groups as well as patch names, as OpenFOAM does; a definition that
  listed a group (such as `wall`) gave an empty area mesh before.
- `mapFields` function object: overlaps below 1e-6 of a cell's volume are
  dropped and the weights normalised before summing, as OpenFOAM's
  meshToMesh does; mapped values were up to 1e-7 (relative) off in cells
  with sliver overlaps.
- Turbulence model coefficients written straight in the `RAS`/`LES` dictionary (with no `<model>Coeffs` sub-dictionary) are now read, as every OpenFOAM version does. Vela used the defaults before.
- OpenFOAM 14 cases: turbulence and `eddyDiffusivity` coefficients (such as `Prt`) in a `<model>` sub-dictionary (`kOmegaSST { betaStar 0.12; }`) are now read, as OpenFOAM 14 does before `<model>Coeffs`. Vela used the defaults before.
- Decomposed OpenFOAM 13 cases with non-conformal couples no longer hang at start-up when only some processors hold a `nonConformalProcessorCyclic` patch: all processors now take the same cyclicAMI fallback.
- OpenFOAM 13 tutorial Allrun scripts now get through the utility steps
  around the solver. `foamDictionary -quiet` prints nothing and returns the
  lookup's status. `splitMeshRegions` overwrites by default in OpenFOAM 13
  cases (`-noOverwrite` writes to the next time, `-overwrite` prints the
  deprecation line) and writes OpenFOAM 13's `mappedWall` entries, with
  `extrapolatedCalculated` interface fields. `blockMesh` reads `type
  triSurface` geometry, including a gzipped copy, and projects block faces
  with OpenFOAM 13's stopping rule. `createBaffles` takes the `surface`
  selection. `foamPostProcess -func` accepts a function written over several
  lines. A raw `patchSurface` writes OpenFOAM 13's single `.xy` file. The
  `removeObjects` configuration and the `wallBoilingProperties` configuration
  are built in. `codedFixedValue` writes its value where OpenFOAM 13 does,
  and coded code can use `transform`, `Rx`/`Ry`/`Rz` and `Field::append`.
  `decomposePar` writes CSV tables in OpenFOAM 13's layout, keeps field
  `sources`, and decomposed runs read relative table files from the case.
  Gate `of13AllrunForms`; `createZones` covers the `surface` selection.
- `blockMesh` projects onto geometry when the dictionary sets `convertToMeters` or `scale` (OpenFOAM 13 pipeBend), in the dictionary's units as OpenFOAM does, instead of refusing it.
- OpenFOAM 13/14 cases read `#includeEtc "caseDicts/setConstraintTypes"` as OpenFOAM 13 has it (with the non-conformal types), even when `WM_PROJECT_DIR` names another OpenFOAM install.
- OpenFOAM 13 buoyant `fluid` cases with field relaxation now follow OpenFOAM 13: `rho` is relaxed after it is taken from the thermo at the start of every pressure corrector (transient runs too, and only once in steady runs), the thermodynamic `p` is relaxed after the correction, and the previous iterates of the first PIMPLE iteration are stored before the density equation. Found by the OpenFOAM 13 settings sweep (hotRoom with `relaxationFactors { fields { ".*" 0.7; } }` was 5e-2 off in `p_rgh`).
- `collapseEdges` in OpenFOAM 13/14 cases writes over the mesh unless `-noOverwrite` is given, with OpenFOAM 13's compact mesh note and no empty zone files.
- `decomposePar` writes OpenFOAM 13 `codedFixedValue` patch fields in OpenFOAM 13's own form instead of refusing them.
- OpenFOAM 13 decomposePar: a `uniformTotalPressure` patch with a `p0` Function1 dictionary and no `value` is now set to p0 at the field's time, as OpenFOAM 13 does (the TJunction tutorial). It was refused before. OpenFOAM 13 reconstructPar now writes the `values` of table Function1 dictionaries in patch fields one row per line, as OpenFOAM 13 does.
- OpenFOAM 13/14 `decomposePar` with `libs ("libatmosphericModels.so")` (fluid/stackPlume): the patch types that library brings are written as OpenFOAM 13 writes them (atmospheric boundary layer inlets, rough-wall `nut`, `alphatWallFunction` with `Prt`, `epsilonWallFunction` and `kqRWallFunction` with the cells' values), `freestreamPressure` writes `supersonic`, the mesh's `cellLevel` and `pointLevel` are decomposed, and Lagrangian cloud sources keep their units and write a constant `Function1` as a dictionary. The whole stackPlume Allrun now runs through the mesh and utility steps with only VelaCFD.
- OpenFOAM 13 `decomposePar` decomposes a point field that exists only as `<name>.orig` (for example DTCHullMoving's `pointDisplacement.orig`) as `<name>`, the same as the volume fields. Before this, the processors got no `pointDisplacement` and the decomposed run stopped.
- OpenFOAM 13 turbulentDispersion: the eddy lifetime is the smaller of the two time scales, as in OpenFOAM 13 (was the larger).
- OpenFOAM 13 `decomposePar`/`reconstructPar`: epsilon and omega wall functions take the cells' values, freestreamPressure writes `supersonic`, and the atmospheric boundary-layer conditions decompose.
- Decomposed reacting runs with local time stepping smooth the time scale across processor patches, and with mechanism reduction every process solves the species active on any process (OpenFOAM's `syncSpeciesActive`), so OpenFOAM 13's DLR_A_LTS runs on 6 processes instead of stalling.
- OpenFOAM 13 Lagrangian size distributions continue from a stored `rndGen` state (written with the field, and by `decomposePar` into every processor's file) instead of reseeding.
- OpenFOAM 13 `reconstructPar` writes the sub-dictionaries of the Lagrangian library's sources (`distribution`, `uniformFixedValue`, ...) after a padded keyword, as OpenFOAM 13 does.
- OpenFOAM 13 multiphaseEuler: the phase alphat update (`alphat = rho nut/Prt`, before the energy equations) no longer overwrites `fixedValue` patches such as an inlet's `alphat` of 0, as OpenFOAM 13 leaves them alone. Heated turbulent cases were off at the inlet: the multi-region wallBoiling tutorial now follows OpenFOAM 13 to 4e-9 over 6 steps (was 8e-4).
- OpenFOAM 13 multiphaseEuler population balances now run decomposed.
  Before, Vela refused them, and lifting that refusal overran a buffer
  because wall faces were taken from the undecomposed patch numbering. The
  4-processor bubblePipe tutorial is as close to OpenFOAM 13's 4-processor
  run as the serial runs are to each other. The gate `of13EulerTitania`
  gained a 2-processor run.
- OpenFOAM 13/14 multiphaseEuler decomposed runs match OpenFOAM's own decomposed runs where they used to stop or differ: a `mappedValue` with `samePatch`, as `decomposePar` writes it (`neighbourPatch` naming the patch itself), is read back instead of refused; a mapped patch sampling a patch on another processor takes the translation between the two patches from centroids summed over all processors; and `wallDamped` lift with `zeroInNearWallCells` keeps the neighbour's undamped force on processor faces, as OpenFOAM does.
- OpenFOAM 13 multiphaseEuler: the pressure solve uses `p_rghFinal` on the last
  corrector of every outer corrector, as OpenFOAM 13's PISO control does (it
  was used only in the last outer corrector).
- OpenFOAM 13 `multiphaseEuler`: an `isothermal` bubble diameter is `d0` until the first `fluid.correct()`, as in OpenFOAM 13, so the first outer corrector's phase change uses it. Cases away from `p0` (bubbleColumnEvaporatingReacting runs at 10 bar) no longer differ from the first step.
- OpenFOAM 13 multiphaseEuler runs restarted from a written time match OpenFOAM's own restarted runs: `mixtureKEpsilon` writes `epsilonm` with its walls as `epsilonmWallFunction`, so that a restart reads them back as the wall function (they were written as `fixedValue`, and epsilon differed by 19% after a restart); with MRF zones each moving phase writes and reads back its face velocity `Uf.<phase>`, whose normal part now follows the absolute flux (the velocities differed by 7% after a restart).
- OpenFOAM 13 multiphaseEuler cases adjust the time step by OpenFOAM 13's rule (at most `deltaTFactor`, default 1.2, times the previous step, and maxCo/Co times it), not v1912's, so runs whose Courant number drops quickly no longer fall behind OpenFOAM's time steps. The massSource energy source reads OpenFOAM 13's `uniformHe` keyword, and `prghTotalPressure` accepts the `psi none; gamma 1;` entries OpenFOAM 13 writes.
- OpenFOAM 13 multiphaseEuler: `Gauss linearUpwind <grad>` now uses the
  named gradient scheme for U, h, K, p/rho and the species (it used
  `grad(<field>)`); the same fix applies to the phase momentum equations
  of the v1912/v2412 Euler solvers.
- OpenFOAM 13 multiphaseEuler: phase change now enters the phases' k and
  omega/epsilon equations (the other phase's value for the incoming
  mass), alphat is updated only before the energy equations (the written
  alphat lags nut as in OpenFOAM 13), and every phase keeps Cp and kappa
  from its last thermo update.
- Mapped patches: a sample point that lies exactly on a face between two
  cells now picks the lower cell index, as OpenFOAM does.
- OpenFOAM 13 isothermalFilm/film: gradient schemes other than `filmGauss` (leastSquares, limited, pointLinear, ...) are now used as written; Vela had silently replaced them with Gauss linear (rivuletPanel was up to 100% off). Time schemes other than Euler are now refused instead of silently run as Euler.
- OpenFOAM 13 `isothermalFilm` with `nCorrectors` 2 or more now interpolates the film fraction again in every corrector, as OpenFOAM 13 does (velocity differed by 2e-5).
- OpenFOAM 13/14 `financialFoam` writes OpenFOAM's single raw set file `postProcessing/financialFoam/<time>/financialFoam.xy` (columns x, V, delta) instead of v1912's `graphs/<time>/V.xy` and `delta.xy` (new gate foundationFinancial).
- OpenFOAM 13/14 cases: `sets`, field operations such as `mag`, `time` and `fieldMinMax` now write their row at the start time, as OpenFOAM's `executeAtStart` does (shockTube's graph at time 0 is identical to OpenFOAM 14's).
- OpenFOAM 13/14 `wallHeatFlux` writes OpenFOAM's columns (`min [W/m^2]`, `max [W/m^2]`, `Q [W]`, `q [W/m^2]` with the patch-mean flux), the time as a number, and a row at the start time computed from `alphat` as read.
- OpenFOAM 13/14 `volFieldValue` accepts `minMag` and `maxMag`, and `min`, `max`, `minMag` and `maxMag` with `writeLocation` write the location and cell of the extreme value, as OpenFOAM 13 does. Its log line and read report follow OpenFOAM 13.
- OpenFOAM 13 `specieFlux` and `cutLayerAverage` write their start-time row.
- v1912 `solverInfo` columns follow OpenFOAM v1912's own field order.
- OpenFOAM 13 multi-region cases: `residuals` of a solid region reports its energy `e`; function objects of a compressibleVoF region run, and a compressibleVoF region hosts the solid regions' function objects when the case has no fluid region; coupled walls keep the values read from file until their first update, so start-time rows match OpenFOAM 13.
- `wallHeatFlux` with `phase` is refused with a clear message instead of being ignored.
- OpenFOAM 13 `flowRateInletVelocity` profiles (`laminarBL`,
  `turbulentBL`, any Function1) now run decomposed when the inlet lies whole
  on one processor, as in the titaniaSynthesisSurface tutorial. An inlet
  split between processors is still refused. The 4-processor tutorial now
  matches OpenFOAM 13's 4-processor run as closely as the serial runs
  match. The gate `foundationInletProfile` gained both cases.
- OpenFOAM 13 cases can cache `kEpsilon:G` (controlDict `cacheTemporaryObjects`) and write it with `writeObjects`, as `tmp<kEpsilon:G>` after the wall functions, as OpenFOAM 13 does (pitzDailySteady and pitzDailySteadyMappedToPart).
- OpenFOAM 13 meshes with a `mappedInternal` patch that names a `neighbourRegion` (the CHT wallBoiling inlet) are read by the mesh utilities instead of being refused. `splitMeshRegions` drops the entry when it names the patch's own region, as OpenFOAM 13 does. Solvers still refuse a `mappedInternal` patch that samples another region.
- OpenFOAM 13 cases: autoPatch, combinePatchFaces, extrude2DMesh,
  mergeOrSplitBaffles, polyDualMesh, removeFaces, splitCells, stitchMesh and
  refineWallLayer overwrite the mesh by default, as OpenFOAM 13 does, and take
  `-noOverwrite` to write it to the next time.
- The CUDA build of the OpenFOAM 13 multiphaseEuler path (a function-local type captured by a device lambda).
- Foundation multiphaseEuler cases run with `VELA_V1912_FORMS` keep v1912's reactingMultiphaseEulerFoam steps again.
- OpenFOAM 13 multiphaseEuler uses the Final pressure solver on the last corrector of every outer iteration, as OpenFOAM 13's pisoControl does, not only the last outer iteration.
- OpenFOAM 13 cases: `turbulentMixingLengthDissipationRateInlet` uses its own `Cmu` (default 0.09), as OpenFOAM 13 does, instead of the turbulence model's (0.0845 for RNGkEpsilon).
- Euler-Euler momentum convection with `linearUpwind <grad scheme>` now uses the named gradient scheme (for example `limited`), not `grad(U)`'s.
- OpenFOAM 13 `mappedInternal` inlets sample the lower-numbered cell when the sample point lies on a face between two cells, as OpenFOAM 13's cell search does (bubblePipe's recycled inlet sat exactly on a cell face).
- OpenFOAM 13 `phaseTurbulenceStabilisation` skips another phase whose fractions equal this phase's in every cell, as OpenFOAM 13 does (it compares the fraction values).
- OpenFOAM 13 heat transfer models default `residualAlpha` to the square root of the two phases' (v1912: the dispersed phase's); it matters where the dispersed fraction is below its residual value.
- `system/functions` (OpenFOAM Foundation's function object file) is read as Foundation syntax, so `#includeFunc` calls with dictionary arguments such as `cellZone={...}` work.
- OpenFOAM 13 EulerImplicit chemistry sized its per-cell work space one temperature-pressure vector short, writing past the end of the buffer in the last cells (seen as a heap corruption on a 96-cell reacting case).
- OpenFOAM 13 multiphaseEuler: the phase species (`<specie>.<phase>`) are visible to function objects, so `sets`/`graph` output carries their columns (titaniaSynthesis was missing TiCl4, O2 and Cl2).
- OpenFOAM 13 cases: `volFieldValue`, `surfaceFieldValue` and `yPlus` write the start-time row (and `0/yPlus`) as OpenFOAM 13 does.
- OpenFOAM 13 multiphaseEuler: the virtual-mass substantive derivative is only built for phases in a pair with virtual mass, so cases without a `div(phi.<phase>,U.<phase>)` scheme run.
- OpenFOAM 13 multiphaseEuler with a reference phase on a mesh with coupled patches (cyclic, processor, non-conformal couples): the reference phase's fraction now reaches the coupled ghost cells, which were stale in the alpha solve.
- OpenFOAM 13/14 multiphaseEuler with isothermal phases (mixerVessel2D): the energy solver entry that OpenFOAM leaves unread no longer stops a `-strict` run.
- OpenFOAM 13 tutorials whose Allrun runs decomposed now get through Vela's utilities:
  - `decomposePar` decomposes a lone `<field>.orig` under its plain name, writes `processorCyclic` patches and their values as OpenFOAM 13 does, takes `outletPhaseMeanVelocity` values from the cells when the file has none, and writes OpenFOAM 13's `tangentialVelocity` Function1.
  - Patch conditions no longer ask for a `value` on processor patches with no faces (`plenumPressure`, `pressureInletVelocity` and others).
  - `foamDictionary` reads and changes files that are a bare list (`polyMesh/boundary` as `entry0`), takes OpenFOAM 13's `-set "a=1, b=2"` form, and writes short word lists (`inGroups`) on one line as OpenFOAM does.
  - `splitMeshRegions` overwrites by default in OpenFOAM 13 cases (`-noOverwrite` keeps the old time).
  - `reconstructPar -allRegions -newTimes` works for OpenFOAM 13 cases.
  - `setFields -parallel` sets each processor's fields.
  - OpenFOAM 13's mesh-generation `#includeEtc` files are found by every utility.
- OpenFOAM 13 and 14 cases: utilities that rewrite fields now write `omegaWallFunction`/`epsilonWallFunction` (patch-internal value, `beta1` and `blended` first), the mixing-length turbulence inlets (`phi` and `k` always), a patch `libs` list and `mappedValue` with `samePatch` the way OpenFOAM 13/14 do.
- OpenFOAM 13 `potentialFoam` runs on cases whose `constant/dynamicMeshDict` moves the mesh (such as compressibleVoF ballValve), as OpenFOAM 13 does: it reads the dictionary but never moves the mesh.
- OpenFOAM 13 `probes` and `patchProbes` write their start-time row, as OpenFOAM 13 runs every function object at the start.
- OpenFOAM 13/14 `surfaces` with `surfaceFormat raw` write one `<surface>.xy` per surface (OpenFOAM's raw set writer on the face centres or points, every field in it), not v1912's `<field>_<surface>.raw`; cut-plane face centres follow OpenFOAM 13's face centre.
- OpenFOAM 13/14 `tr`, `multiply` and `layerAverage` at the start time: an input that does not exist yet (fieldAverage's means) gives no result instead of an error, and layerAverage no longer sees an algebraic LES model's `k`. Graph column titles of the column width or longer are cut to "..." as OpenFOAM writes them (channel395).
- `refineMesh` cuts cells as OpenFOAM's refinement iterator does: a loop that conflicts with an earlier cut of a shared edge or face is dropped (OpenFOAM 13 prints its "unexpected bad cut" warning) and its cell is cut again on the refined mesh; the geometric cutter cuts through existing points close to the plane and snaps cuts within 0.1 of an edge end. Wedge patches are no longer refused. OpenFOAM 13's incompressibleVoF/nozzleFlow2D and mesh/refineMesh/sector now give OpenFOAM 13's meshes exactly.
- `vela foamDictionary` on OpenFOAM 13 cases prints `New entry` for `-entry ... -set`, as OpenFOAM 13 does, so the mesh/refineMesh/sector tutorial's Allrun runs with Vela alone.
- The Foundation's `residuals` function object in OpenFOAM 13 and 14 cases: columns in the listed order, a column per solved component, and the N/A row at the start time.
- OpenFOAM 13 and 14 cases: probes in another region write to `postProcessing/<region>/<name>/`, a `volFieldValue` whose fields don't exist yet writes nothing and makes its file at its first write (in that time's directory), and `executeAtStart` is read for every function object.
- OpenFOAM 13/14 `residuals` lists tensor fields (planarPoiseuille's Maxwell `sigma`) by their valid components, as OpenFOAM's `fvMesh::validComponents` does, and the solver records every vector or tensor solve under its own field name (they were filed under U, so U's residual could come from another solve).
- OpenFOAM 13/14 cases: `$<file>!<keyword>` inside an included file (an `#includeFunc` configuration such as moodyChart's `Uprofile`) is read relative to the top-level dictionary's directory, as OpenFOAM does, instead of being refused.
- OpenFOAM 13 `mapFields <source> -case <target>`: a relative source case is taken from the working directory, as OpenFOAM 13 does (icoFoam cavity's cavityFine step).
- OpenFOAM 13 `cacheTemporaryObjects` is also read from `system/controlDict.orig` when there is no controlDict (moodyChart's `gradPUSu`).
- OpenFOAM 13 `createBaffles` and `setFields` accept the `MULES` debug switch (damBreakPorousBaffle, merged from damBreakLaminar).
- OpenFOAM 13 `multicomponentFluid` (also with clouds): field relaxation of `rho` relaxes towards the iterate OpenFOAM 13 stores at the top of the PIMPLE loop, before the first iteration's continuity equation. With `nOuterCorrectors 3` and `fields { rho 0.7; }` Vela was 1e-1 off on counterFlowFlame2D; it now matches to 1e-8.
- OpenFOAM 13 and 14 `faceLimited` gradients: calculated patches (a thermodynamic density's) no longer bound the limiter, as Foundation's `calculatedFvPatchField` does not fix the value. shockFluid with `faceLimited` was 1e-3 off.
- OpenFOAM Foundation units written with spaces, such as `Su 0.3 [ m / s];` as foamDictionary writes them, are now read (XiFluid refused them).
- OpenFOAM 13 `surfaceFeatures` logs the `nonManifoldEdges no` and `openEdges no` subset lines, as OpenFOAM 13 does.
- OpenFOAM 13 cases: `table` Function1s interpolate and repeat as OpenFOAM 13 does; `volFieldValue`, `surfaceFieldValue` and `bXiProgress` write their row at the start time; the time precision is raised at every step, not only at write times; the multiValveEngine mover uses OpenFOAM 13's double constants and user time step.
- OpenFOAM 13 `createBaffles` converts faces of cyclic patches with `internalFacesOnly` and keeps empty constraint and baffle patches, as OpenFOAM 13 does, so the trayedPipe tutorial prepares its mesh with Vela alone.
- OpenFOAM 13 and 14 incompressibleVoF: the flux correction before the time loop is solved with the `pcorr` settings even when `pcorrFinal` exists, as OpenFOAM does (Vela used `pcorrFinal`). On the OpenFOAM 14 wave3D tutorial (3.2M cells) that solve took 131 GAMG V-cycles to the pcorrFinal tolerance; it now stops at pcorr's relTol after 29, and the starting flux is OpenFOAM's.
- OpenFOAM 13 and 14 incompressibleVoF write the alpha flux as `alphaPhi.<phase>` (was v1912's `alphaPhi0.<phase>`) and the mixture density `rho`, as OpenFOAM does, and a run restarted from OpenFOAM's own output now reads its alpha flux. `prghTotalPressure` accepts the `psi none` and `gamma` entries OpenFOAM 13 writes, so such a restart also passes `-strict`.
- OpenFOAM 13/14 `isothermalFluid` cases with `waveSurfacePressure`: `zeta` is now a registered field, read if present and written, so function objects such as `surfaceFieldValue` can sample it (potentialFreeSurfaceOscillatingBox's poolHeight matches OpenFOAM 13 with converged solvers).
- OpenFOAM 14 cases: pressureInletOutletVelocity reads the per-face `tangentialVelocity` values that decomposePar writes; coded code expands `$name` and `$<type>name` from its dictionary (OpenFOAM 14's `#include "file"(y0=...)` templates); coded field functions have `field.primitiveFieldRef()`; `mesh().boundary().findIndex()`, `List<T>` and typed vector values in `#codeStream`; `#calc "$<vector>{c}.x()"` takes the component.
- OpenFOAM 13/14 VoF restarts: those releases write a contact-angle wall back as `contactAngle { type constant; theta0 ...; }`, and VelaCFD refused that form, so no capillaryRise-style case could restart from a time OpenFOAM wrote. VelaCFD now reads it.
- OpenFOAM 14 `coupledTemperature` walls now read the contact conductance `h` (a uniform value or `wallLayersHeatTransferCoefficient`), which Vela ignored before (78% off in a test case). Each side's `h` lowers the neighbour's conductance as in OpenFOAM 14. Bare `thicknessLayers`/`kappaLayers` are no longer applied to OpenFOAM 14 cases, which OpenFOAM 14 does not read; Vela lists them as ignored. OpenFOAM 13 cases keep their layers.
- OpenFOAM 14 `externalTemperature` walls: `h { type externalWallLayersHeatTransferCoefficient; ... }` and `wallLayersHeatTransferCoefficient` are now supported (they were refused). The layers apply to the convective `h` before the radiative part is added, as in OpenFOAM 14. Bare `thicknessLayers`/`kappaLayers`, which OpenFOAM 14 does not read, are ignored and listed instead of being applied.
- OpenFOAM 14 Crank-Nicolson restarts: OpenFOAM 14 stores the scheme's state as `CrankNicolson:ddt0(U)`, `CrankNicolson:ddtCorrDdt0(phi)` and so on, and VelaCFD looked only for `ddt0(U)`, so it restarted an OpenFOAM 14 case with the scheme cold (planarContraction p 100% off). VelaCFD now reads those files, and writes its own state under the same names in OpenFOAM 14 cases.
- OpenFOAM 13/14 decomposePar carries `refinementHistory` to the processors, and in OpenFOAM 14 cases also `level0Edge` (as OpenFOAM 14 writes it), instead of refusing a refined mesh (incompressibleFluid/pipeCyclic).
- OpenFOAM 14 `radiationProperties` with coefficients in sub-dictionaries named after the model (`constant { absorptivity ...; }`, `fvDOM { nPhi ...; }`) now run. Vela stopped with "constantAbsorptionEmissionCoeffs not found" before.
- fvDOM in OpenFOAM 13 and 14 cases: `greyDiffusiveRadiation` walls now take the reflected flux as the Foundation does, from each ray's incident flux as stored at its last update. Vela used v1912's rule (the rays' current wall values), which put G 3% off at the first step of a test room with emissivity 0.8. v1912 and v2412 cases are unchanged.
- `vela refineMesh` with `hexRef8 yes` now refines several zones in turn, as OpenFOAM 14 does: the refinement levels, refinement history and level-0 edge carry from one zone to the next, so nested and overlapping zones refine again. OpenFOAM 14's hotWire solid region now matches OpenFOAM 14 file for file.
- OpenFOAM 13/14 `refineMesh -region <name>` now refines region meshes, the
  `hemisphere` zone generator is supported, OpenFOAM 14 writes hexRef8 files
  in binary when asked and keeps `level0Edge` as a
  `localUniformDimensionedScalarField`. A hotWire-style solid region refines
  identically to OpenFOAM 14.
- Single-precision builds no longer fail on createBaffles' OpenFOAM 13
  surface selections; they now refuse them.
- OpenFOAM 13/14 restarts of compressible and VoF cases: `dpdt` now starts at 0 (the fluid modules create it so); the energy equation's `he` and `K`, which have no `_0` file, take one Euler step, as OpenFOAM's backward scheme does for a field without two old levels; and the VoF mixture density's old levels in a Crank-Nicolson restart are the density after the first alpha solve. Each was silently off before (hotRoom backward 2e-3, damBreak Crank-Nicolson 5e-2).
- Compressible backward restarts wrote the `phi_0` they had read back unchanged at every later write, so a second restart from such a time started from a stale flux. They now write the flux's real old level.
- OpenFOAM 14 cases without an OpenFOAM install: VelaCFD's own
  `caseDicts/setConstraintTypes` gives the coupled constraint types no
  `value`, as OpenFOAM 14 does, so a field-function internal field no
  longer breaks a nonConformalCyclic patch (rotatingCube).
- decomposePar on a binary case wrote a variableHeightFlowRate (or
  overset) patch without a value as broken text.
- OpenFOAM 14 blockMesh scales the patches' lengths with the points (`convertToMeters`, `scale`): a mapped patch's `offset` or `distance` and a cyclic's `rotationCentre` or `separation` (incompressibleFluid/mixerSRF, pitzDailyLESDevelopedInlet).
- OpenFOAM 14 cases run by legacy applications that keep their own equations (rhoPorousSimpleFoam, porousSimpleFoam, adjointShapeOptimisationFoam) use those equations, as on OpenFOAM 13 cases, instead of the solver modules' forms.
- `vela surfaceFeatures` accepts OpenFOAM 13/14 `subsetFeatures { nonManifoldEdges no; }`, which drops edges with more than two faces (motorBikeSteady). In OpenFOAM 14 cases a region edge is flat only within 0.1 degrees; OpenFOAM 13 keeps its 0.1 radian tolerance.
- Overset solvers on CPU builds keep the multicolour DIC/DILU order again, as
  they did before the natural-order default for meshes below 25k cells
  (#565). With the natural order, overRhoPimpleDyMFoam twoSimpleRotors with
  a symmetry patch drifted 1.1e-8 from OpenFOAM v1912 against the gate's
  1e-8 limit. `VELA_NATURAL_DIC=1` still forces the natural order.
- Overset (v2412) in decomposed runs: the ghost exchange after hole cells copy their live neighbour's value runs on every processor; a processor without such cells skipped it, so decomposed rotatingSquare stopped with an MPI error in step 2.
- Overset solvers in decomposed runs: hole rows with a zero diagonal take OpenFOAM v2412's normalisation walk across processor faces (was refused). Decomposed hotCylinder matches OpenFOAM serial to 1e-10 on 2 and 4 processors.
- overPimpleDyMFoam, overSimpleFoam, overRhoPimpleDyMFoam, overRhoSimpleFoam and overInterDyMFoam (v1912 and v2412 forms): HbyA is a copy of U assigned the constrained rAU*H, so symmetry, wedge and other transform conditions now evaluate on it and carry no normal flux, and inletOutlet keeps its inlet value. Cases with a symmetry wall were off by 1e-2 to 5e-2.
- `vela polyHexcoreMesh`: a cube holding a convex corner of the surface (such as a building's vertical edge) is split into two convex cells along the edge, each with a flat wall, instead of one cell whose wall is bent across the edge and acts as a chamfer up to a cube wide. A 28 m box's drag no longer depends on where it sits on the cube lattice (±0.9% instead of ±4% at 16 cubes across, matching snappyHexMesh; one level finer 49.6 kN against snappyHexMesh's 49.4 instead of 46.5), and windAroundBuildings' building drag is 0.8% under snappyHexMesh's instead of 4.2%.
- Restarts with fvDOM radiation (every OpenFOAM version) and P1 radiation (v2412 and later): the radiative wall flux `qr` is now read from the start time when the file is there, as OpenFOAM does. Coupled temperature walls use it before the radiation is solved again, so a restarted conjugate heat transfer case took its first step with no radiative flux (3e-3 K in the air, solids 2e-5 of their temperature rise off OpenFOAM after two more iterations). A `qr` file whose patches are not `calculated` is refused by name.
- reactingFoam (OpenFOAM 13 `multicomponentFluid`) with local time stepping runs decomposed: the time-step smoothing crosses processor patches (multicomponentFluid/DLR_A_LTS).
- `vela redistributePar -reconstruct` accepts `-constant`, reads collated `processors<N>/` data, and refuses (instead of reconstructing fields onto a stale mesh) when the undecomposed mesh is missing or a processor's `faceProcAddressing` no longer fits its mesh, the cases where OpenFOAM merges the processor meshes.
- Collated `processors<N>/` reading keeps plain global objects (hexRef8's `level0Edge`) for every processor instead of refusing them.
- Restarts of the laminar `Maxwell` model now read and write the polymer stress's old time (`sigma_0`) and, with Crank-Nicolson, its scheme state (`ddt0(sigma)`), as OpenFOAM does. Before, a restart silently began from a different stress history (8e-2 off OpenFOAM's restart).
- `freestreamPressure` now starts with a value fraction of 0 in every dialect, as OpenFOAM v1912 and v2412 do. The first step of a run, or of a restart, used the fixed-value side before (airFoil2D with SIMPLEC was 4e-3 off on restart).
- Overset restarts read the start time's `cellTypes` as the stencil's old-time cell types, as OpenFOAM does. Before, the first hole cut after a restart treated every cell as previously calculated, so former holes came back differently (v2412 rotatingSquare restarts were 74% off; now 1e-14).
- OpenFOAM 13/14 cases: SpalartAllmaras sets nut from the fv1 of the nuTilda before its solve, as OpenFOAM 13 and 14 do (v1912 and v2412 recompute fv1); nut was up to 16% off.
- OpenFOAM 13/14 cases: kOmega and v2f bound omega and epsilon by nutMaxCoeff in place of the v1912 bound (which replaced negative values by a neighbour average), and kOmega writes its production as gamma G omega/k; nut was up to 90% off near walls.
- OpenFOAM 13/14 cases: the vanDriest LES delta takes OpenFOAM 13's wall distance (exact distances to the wall polygons for two cell layers, carrying their y*); nut was 7e-5 off near walls. yPlusCutOff is read.
- OpenFOAM 14 cases: model coefficients are read from OpenFOAM 14's `<type> { }` sub-dictionaries for LES deltas (cubeRootVol, vanDriest, Prandtl, smooth), LES filters (laplace), generalised-Newtonian laminar models, fvModels and fvConstraints, and the rotorDisk flap and fixedTrim coefficients; `<key>Coeffs` is no longer read for a Function1, as in OpenFOAM 14. Before, an OpenFOAM 14 case such as `cubeRootVol { deltaCoeff 1.3; }` ran with the default coefficient.
- Single-precision builds: the linear solvers' breakdown guards compared against 1e-300, which is 0 in float, so a PBiCGStab breakdown (a round-off right-hand side, as in a still fluid) produced NaN. Float builds now use 1e-37, and PBiCGStab also stops on a zero `r0 . A y`.
- `vela snappyHexMesh` on v2412 cases follows explicit feature edges with
  v2412's particle tracking (its cell locate, tet-face hit tolerance and
  stuck-track counter), so feature edges lying on mesh faces refine the
  same cells as v2412: snappyMultiRegionHeater's mesh is now identical
  (it differed from the first feature refinement on).
- `vela snappyHexMesh` (v2412): with `useLeakClosure` the buffer layers of the cell removal skip the hole-closure `frozenPoints` (and a `frozenFaces` faceZone), exposed faces without a patch take the nearest patch with v2412's warning instead of being refused, and the face search of the feature snap (with its "Did not find surface near face centre" warnings) also runs with implicit and explicit feature snap off. The `mesh/snappyHexMesh/sphere_gapClosure` tutorial is now identical to v2412.
- `vela snappyHexMesh` on OpenFOAM v2412 cases now takes a symmetryPlane's normal as v2412 does (the normalised sum of the face area vectors, not the average unit normal), so snap displacements on slightly tilted symmetry planes match to the last bit. airfoilWithLayers is now identical to v2412, layers included.
- `vela snappyHexMesh` (v2412 cases): a `refinementSurfaces` entry that names no geometry now gives v2412's warning instead of a refusal; each triangle's cached level now takes the region of the triangle nearest its centre, as OpenFOAM does (the "uncached triangles" count and the cached levels on touching surfaces now match); v2412's `wrongFaces` set header keeps the case's write format. The heatTransfer cpuCabinet tutorial's snappyHexMesh is now identical to v2412.
- Steady solidFoam now stops when the `SIMPLE` `residualControl` is met, as
  OpenFOAM does, instead of always running to `endTime`.
- `externalWallHeatFluxTemperature` in solid regions reads `h` and `q` as
  constant PatchFunction1s (`h constant 10;`, as the v2606 tutorials write
  them).
- `solverInfo` with a field pattern such as `(".*")` now writes a column
  group for every solved field the pattern matches (it wrote a header with
  no columns), and the residuals it writes and publishes are rounded to the
  controlDict `writePrecision`, as OpenFOAM's solver performance dictionary
  keeps them.
- `vela subsetMesh -overwrite` no longer leaves an empty start-time directory when there are no fields to subset (OpenFOAM makes the directory only to write into it).
- `surfaces` function object: `patch` and `patchInternalField` surfaces on meshes with coupled patches (cyclics, non-conformal couples, processor patches) took the wrong mesh faces and could crash at start-up.
- OpenFOAM 13 `surfaces`: `writeEmpty` is read, empty surfaces of any type are skipped otherwise, an empty legacy VTK surface is written as OpenFOAM 13 writes it, and a patch surface no longer includes the faces of non-conformal patches.
- OpenFOAM 13 cases whose `system/controlDict` exists only as `controlDict.orig` now run, and their `caseDicts/functions` configs are found when the controlDict itself includes them.
- `vela topoSet` (v2412) writes a new `faceZoneSet` made by
  `setsToFaceZone` in the order v2412 adds its faces (the faceSet's hash
  order), not sorted.
- OpenFOAM 13/14 cases: LamBremhorstKE follows OpenFOAM 13's form (its damping functions, epsilon source and bound); nut was up to 81% off.
- OpenFOAM 13/14 cases: SSG takes OpenFOAM 13's terms and bounds; R was up to 12 times off. LRR's wall-reflection term follows OpenFOAM 13 (R 7% off near walls before).
- OpenFOAM 13/14 cases: LienCubicKE uses OpenFOAM 13's small number (DBL_EPSILON) in its damping and wall terms, and the wall distance on wall faces is OpenFOAM 13's DBL_EPSILON; nut was up to 9% off.
- OpenFOAM 13/14 cases: kkLOmega no longer stops on a missing wall-distance field.
- OpenFOAM 14 cases: qZeta reads q and zeta when they are present and bounds zeta as OpenFOAM 14 does; nut was up to 11 times off.
- OpenFOAM 13/14 cases: SpalartAllmarasDES, SpalartAllmarasDDES and SpalartAllmarasIDDES leave out ft2 and the low-Reynolds correction, use OpenFOAM 13's shielding constants (8, 3) and the IDDES shielding function of nuEff, as OpenFOAM 13 does; nut was up to 150% off. maxDeltaxyz (IDDES delta) takes OpenFOAM 13's form (9e-3 off before).
- OpenFOAM 13/14 cases: kOmegaSSTDES reads CDES and FSST and limits the k dissipation as OpenFOAM 13 does (OpenFOAM 13 has no kOmegaSSTDDES or kOmegaSSTIDDES; Vela now refuses them there by name); nut was up to 8.6% off.
- OpenFOAM 13/14 cases: the epsilon/omega/v2/f bounds no longer overwrite the values of wall-function patches.
- Compressible LRR and SSG (all versions): the viscosity of the stress term was read at the wrong face index on boundary faces, and it was not refreshed between outer iterations (OpenFOAM uses the current thermo's mu/rho; OpenFOAM 13/14 the thermo's density). Velocity was up to 18% off.
- OpenFOAM 13/14 `solver fluid` transient cases with an incompressible thermo (rhoConst, incompressiblePerfectGas, icoPolynomial, ...): pRefCell/pRefValue now set the pressure level, as OpenFOAM 13's pressureReference does (Vela applied them in steady runs only). In a closed domain the velocity was up to 45% off.
- OpenFOAM v2412 cases: `compressible::turbulentTemperatureCoupledBaffleMixed` walls with `thicknessLayers`/`kappaLayers` now lower each side's own conductance by that side's layers, as v2412 does, instead of using the radiative coupled type's rule (layers in series with the neighbour). Temperatures across such walls were off by the whole layer effect.
- `vela mergeMeshes` and `vela setFields` no longer refuse a `DebugSwitches` entry `drivenLinearMotion` on OpenFOAM v2412 cases (v2412 registers it in both): the `floatingBodyWithSpring` overset preparation now matches v2412.
- fvDOM radiation in OpenFOAM v2412 and later cases: `greyDiffusiveRadiation` walls now apply the external flux `qRadExt` (along `qRadExtDir`, or along each face's inward normal when no direction is given), as v2412 does. Before, the entries were read as unused and the flux was left out.
- OpenFOAM v2412 VOF solvers (icoReactingMultiphaseInterFoam and the other InterSolver family members) now use the laminar generalizedNewtonian model's viscosity in the momentum equation instead of the mixture viscosity (inertMultiphaseMultiComponent was 100% off in U). The PIMPLE correctPhi entry on a static mesh and the T solver's residualAlpha are now marked read.
- The generalizedNewtonian laminar model now refuses to run in a solver whose momentum equation does not take its viscosity, instead of running silently with the fluid viscosity.
- An OpenFOAM.com `#includeFunc` whose template exists nowhere now stops the read with an error, as OpenFOAM does, instead of being dropped without a word; an OpenFOAM.com `scalarTransport(T)` template now reads v2412's form rather than OpenFOAM 13's.
- v2412 cases: `surfaceDisplacement` clips a point's move by its length and `displacementSBRStress` takes the displacement gradient after the boundary update, as OpenFOAM v2412 does; SnakeRiverCanyon matches v2412 (gate `moveDynamicMesh2412`).
- v2412 mesh utilities: `topoSet` writes cell, face and point sets in v2412's hash-table order; `snappyHexMesh` writes the binary level files' header in v2412's order and creates v2412's empty `frozenPoints` point zone when it zones the mesh (`locationsOutsideMesh` with zoning is refused); `checkMesh` logs "Create time" and writes `cellToRegion` with v2412's blank line and `blockMesh -region` logs "Generating mesh for region".
- v2412 `reconstructPar`: point fields keep the patch fields of the extra (meshPoint) point patches listed in `polyMesh/pointMesh/boundary`, and `DebugSwitches pointBoundaryMesh` prints each point mesh as v2412 builds it; `decomposePar` refuses a `pointMesh/boundary` (not ported).
- v2412 `PDRblockMesh`: v2412's log (lists without sizes, the outer-region report and generation line), `expansion uniform|ratio|relative` and `-no-outer`; an active box or sphere outer region is meshed as v2412 does (its generated blockMeshDict through `vela blockMesh`, box0 and simplePipeCage identical), extend is refused. `blockMesh` reads a bare ratio inside an edge grading list.
- v2412 `extrudeMesh`: the `polyline` extrude model (surface carried along line, arc, spline and polyLine block edges, with v2412's start-off-surface warnings); the extrudeMesh polyline and overset cylinderMesh tutorials are identical. A VTK surface's `region` FIELD with one region (all 0) is read on v2412 cases.
- v2412 `topoSet`: set files in binary cases keep "format binary" in their header (the labels stay text, as v2412 writes them).
- `vela blockMesh` runs `mergePatchPairs` on v2412 cases as v2412 does: one pair after the other (patches that share points included), `Side0Zone`/`Side1Zone` names, only the merged patches and empty zones removed, and v2412's merge log and zone summary.
- `vela snappyHexMesh` follows v2412's castellation and layer forms: cell removal without limit shells, the buffer walk that marks kept owners and its nearest-patch fallback (with v2412's warning), the stricter interface refinement test, the curvature/decomposition and layer-specification log lines, v2412's layer table (target column) and level-field layout; an empty `debugFlags` list is accepted.
- `vela polyDualMesh` prints OpenFOAM's "Create time" and "Create mesh" lines.
- `vela checkMesh` checks a later time whose points alone moved (as after `moveDynamicMesh`) with the geometry and quality checks only, as OpenFOAM does, instead of refusing it.
- `vela snappyHexMesh` on v2412 grows cellZones by one layer for `nCellZoneErodeIter -1` (v2412's growCellZone), passes `nCellZoneErodeIter` to the final zoning as OpenFOAM does, and prints v2412's per-region faceZone list and nearestPatch warning.
- `vela snappyHexMesh` on v2412 matches OpenFOAM to the last bit after feature snapping and layer addition: it turns the face centres into offsets from the patch point while synchronising them and takes the thickness of the layers through v2412's layer-slice formula, as v2412 does (the aerofoilNACA0012_directionalRefinement and overSimpleFoam aeroFoil meshes were 1 ulp off in many points). `addLayersControls nOuterIter` other than 1 is refused.
- `vela snappyHexMesh` on v2412 blocks cells between close opposite surfaces (`blockLevel`) with v2412's algorithm (candidate faces grown by a wave within three block sizes of the surfaces, then pairs of opposite rays from each candidate cell near a blocked surface) instead of the v1912 wave; the opposite_walls tutorial is identical to v2412.
- Cases with a v2412 banner: `turbulentDFSEMInlet` uses v2412's eddy
  intensity, closed eddy support and random draw order, and the
  `vanDriest` LES delta takes y and y* from each cell's nearest wall face as
  v2412 does (v1912 cases are unchanged).
- Solar sun tracking (`sunDirTracking`): in OpenFOAM v2412 and later cases the solar clock now wraps the elapsed time into one day, as v2412 does, so on later days the sun stands on the right side of the sky in the morning. Before, a run past the first day put the morning sun on the afternoon side.
- solarLoad with sun tracking in a run from a later start time: the sun now sits at the start time and moves at the first step, as in OpenFOAM, instead of starting from its position at t = 0.
- A v2412 `DEShybrid` nut limiter written as a whole number (`10` rather than `10.0`) is now read as 0, as OpenFOAM v2412 reads it, which turns the limiter off.
- `DESModelRegions` without a DES model no longer stops the run: as OpenFOAM, the field stays 0, the file gets its header and each execute logs "No DES turbulence model found in database". In v2412 cases its default result name is `regions`.
- Crank-Nicolson ddt scheme in decomposed runs: in the VoF solvers, from the third step the momentum equation used the old density in place of the old-old one (the old-old density was dropped because its array also holds the ghost cells), and, in every solver with a Crank-Nicolson ddt(U), the pressure flux correction read `ddtCorrDdt0(U)` from the second step past its array on processor and cyclic faces (OpenFOAM 13 forcedUpstreamWave diverged on 6 processes; results now match the undecomposed run).
- OpenFOAM 13 `prghTotalPressure` accepts the `psi none` and `gamma` entries that OpenFOAM 13's decomposePar writes.

### Performance

- Coloured matrices use less memory: the colour-ordered copies no longer
  keep two index arrays that can be worked out from the others, and the
  multicolour DILU slices are only built for matrices that use a DILU
  preconditioner (GAMG levels and Gauss-Seidel smoothers never do). Peak
  memory on 1M-cell pitzDaily (simpleFoam) and damBreak (interFoam) runs is
  6.5% lower, on the CPU and on the GPU; results are byte-identical.
- Hex refinement (snappyHexMesh castellation, refineHexMesh, dynamicRefineFvMesh): the table of each face's cells is kept between refinement calls and only the refined cells' entries change, instead of rebuilding it for the whole mesh each time. motorBike snappyHexMesh refinement phase 12-15% faster on one core; meshes and adaptive-refinement results unchanged.
- `vela polyHexcoreMesh` wall layers keep faces in flat arrays and read the input faces in place, instead of a small vector per face held twice. motorBike at 4.8M cells: peak memory 5.76 to 5.12 GB, meshing 181 to 166 s, same mesh.
- Clouds on moving meshes keep the previous move's points and cell centres
  on the device (OpenFOAM 13 tracking) and take the wall velocities from
  the device boundary values, instead of copying them through the host at
  every move. Results are unchanged.
- OpenFOAM 13 clouds over a film copy only the film patch's wall
  velocities to the host each step, not the fluid's whole boundary.
- Overset cellVolumeWeight stencil: the cell overlap geometry is shared host/device code, and `VELA_OVERSET_BATCH=1` computes every candidate pair's overlap in one parallel pass before the walk (same stencil to the bit; twoRotorsInter mesh motion 4.2 s to 2.6 s over 20 steps on 4 threads).
- `VELA_OVERSET_BATCH=backend` runs the batched overlap pass as backend kernels (on the GPU in CUDA builds, compiled without fused multiply-adds so the volumes equal the host's).
- polyHexcoreMesh: the cut-cell stage compacts its face lists in place instead of copying them, lowering its peak memory by about a sixth (6M-cell motorBike: 7.3 to 6.1 GB) with the same mesh, and layer addition sizes its output up front. Docs list meshing time and memory up to 9M cells.
- Solvers free the mesh's host copy of its face and cell geometry when the
  time loop starts (the solver's own arrays hold the same values) and copy
  it back only if something asks for it. Peak memory on 1M-cell cases on a
  CPU build drops by about 6% (pitzDaily 3-D 2.65 to 2.50 GB, damBreak 3-D
  2.84 to 2.69 GB); results are byte-identical.
- `vela snappyHexMesh` and the other mesh tools spread three whole-mesh steps over threads: per-cell face lists, the mesh quality checks, and cell centres and volumes. Each cell still adds its faces in the same order, so meshes and geometry are bit-identical at any thread count. motorBike on 4 threads: 178 s to 128 s.

## [0.9.0] - 2026-12-25

### Highlights

- **OpenFOAM v1912:** `vela` now runs all 103 of v1912's solver applications and 157 of its 158 utilities ([features.md](docs/features.md)).
- **Tutorial coverage:** [docs/tutorial-compatibility.md](docs/tutorial-compatibility.md) is new and lists every tutorial's status.
  - **OpenFOAM v1912:** 345 of 393 tutorials match OpenFOAM, all gated in CI. Most of the other 48 are mesh-only, or v1912 itself can't run them.
  - **OpenFOAM v2412:** 369 of 556 tutorial folders match v2412's own results, and 72 more run, with most of their differences explained.
  - **OpenFOAM 13:** 191 of 257 match.
- **OpenFOAM v2412 cases:**
  - **Turbulence and walls:** v2412 formulas, AMI walk, combined wall distance, DES and Curle forms.
  - **Clouds and multiphase:** particle tracking, MPPIC, DSMC, thermo, fvDOM and reacting Euler forms. Also spray cloud functions, isoAdvection on cyclic, moving and refining meshes, and interIsoFoam porosity.
  - **Heat transfer:** heat-transfer, film and thermal shells, and decomposed multi-region runs.
  - **Moving meshes:** overset solvers, moving-mesh rows and icoReactingMultiphaseInterFoam.
  - **Adjoint:** v2412 adjoint optimisation with ISQP, level-set and topology designs.
- **OpenFOAM 13 (Foundation) cases:** functions-module tutorials, steady buoyant and multi-region heat transfer, waves and floating bodies in incompressibleVoF, and VoF regions with film and cloud transfer. Also mass-fraction chemistry (EulerImplicit, seulex, TDAC) and shockFluid on moving meshes. Cases in OpenFOAM 14 syntax are read too.
- **Meshing:**
  - **poly-hexcore mesher:** handles zones, sharp edges and baffles, meshes dirty CAD and uses less memory.
  - **Tet mesher:** gains layers.
- **Speed:**
  - **CPU:** CPU builds keep plain GAMG under solverSelection auto, with faster DIC and Gauss-Seidel sweeps.
  - **Memory:** less memory per cell, with identical results.
  - **Device residency:** fewer host copies on moving meshes, films and multi-region runs.
- **Fixes found by memory checkers:**
  - **Out-of-bounds reads:** Crank-Nicolson ddtCorr ghosts, LES nut on owned cells and the OpenFOAM 13 EulerImplicit work array.
  - **ensemble:** a race in `vela ensemble` that crashed now and then.
- **Release and CI:** every release now runs the Windows zip on a real Windows runner. OpenFOAM packages are cached in CI. Stored gate references can no longer be left out of git without anyone noticing. There is a new weekly AddressSanitizer and ThreadSanitizer job.
- **Not in this release:** the v2412 snappyHexMesh and mesh-utility batch (PR 556) comes in the next release.

### Added

- OpenFOAM v2412 cyclicACMI `scale` in interFoam on static meshes: at every time step the overlap masks become clamp(scale(t)*mask), the coupled and non-overlap faces are rescaled, and the cells next to them get their volumes and centres again, as OpenFOAM v2412 does. A coded `scale` is compiled like the other coded entries. v2412's damBreakLeakage tutorial runs `-strict`; gate v2412AcmiScale matches v2412 through the baffle's opening.
- Validation gate for the adjointOptimisationFoam motorBike tutorials against OpenFOAM v1912. It covers the sensitivity maps and two shape-optimisation cycles with the conjugate-gradient line search, on a level-4 snappyHexMesh mesh.
- `adjointOptimisationFoam` runs decomposed (`-parallel`) and continues a
  v1912 shape optimisation from a time with `uniform/updateMethodDict` (the
  `BFGS-continuation` tutorial): mesh points, parametric coordinates and
  the BFGS/SR1/DBFGS/conjugate-gradient state are read, and every cycle
  writes that state per processor in v1912's layout. Matches OpenFOAM v1912
  `-parallel` over both phases to 1e-12 (gate `adjointParallel`).
- adjointOptimisationFoam updates v2412 topology designs with `updateMethod ISQP`: the L-BFGS Hessian with damping, the interior-point SQP subproblem with the `diag`, `invHessian` and `ShermanMorrison` preconditioners, `includeExtraVars` with the penalty `c`, `targetConstraintReduction`, and v2412's `uniform/updateMethodDict` and `meritFunction` files. Gate `adjointTopologyV2412` gains two ISQP cases and an ISQP must-fail control.
- adjointOptimisationFoam (v2412 cases): the adjoint k-omega SST model (`adjointRASModel adjointkOmegaSST`) with its v2412 boundary conditions (`adjointZeroInlet`, `adjointOutletKa`/`Wa`, `adjointFarFieldTMVar1`/`2`, `kaqRWallFunction`, `waWallFunction`) and dJ/dnut of force and moment objectives; new `adjointKOmegaSSTV2412` gate.
- adjointOptimisationFoam runs the v2412 topology tutorials' `reEval` cases: a `singleRun` without design variables whose adjoint solver is `active false` and `computeSensitivities false` (primal and objectives only, as v2412).
- Old-style solver entries in `fvSolution` (`U smoothSolver { ... };`, a
  solver name followed by its controls) are read as OpenFOAM reads them, and
  adjointOptimisationFoam no longer checks `constant/dynamicMeshDict` (its
  mesh is static), so v2412's 3DBox topology reEval cases run.
- adjointOptimisationFoam supports v2412's `surface` sensitivities (point sensitivities moved to the faces, `includeSurfaceArea` default off) with `smoothSensitivities`: the Helmholtz smoothing on a finite-area mesh of the sensitivity patches, with `radius` or `meanRadiusMultiplier`, `iters`, `tolerance` and `system/finite-area/faSchemes` and `faSolution`. v2412's `multiple` sensitivities now write their files with each type's name or `suffix`, and `writeAllSurfaceFiles` writes the smoothed `faceSensVec`. Primal averaging is switched off with OpenFOAM's warning when `startIter` is past `nIters`. This covers the v2412 sensitivityMaps/motorBike tutorial's options. Gate `adjointV2412` gains a 2-D sbend case, a curved 3-D duct case and a must-fail control.
- adjointOptimisationFoam (v2412 cases): ISQP for volumetric B-spline shape designs, v2412 line searches (Armijo, bisection or quadratic step update), double-sided constraints (`isDoubleSidedConstraint`, `targetLeft`), control-point bounds (`nonOverlappingCPs`, `lowerCPBounds`, `updateBounds`) and `optimisation/convergence`, matched to OpenFOAM v2412 in the `adjointShapeV2412` gate.
- adjointOptimisationFoam (v2412 cases): level-set topology optimisation (`designVariables` of `type levelSet`) with the MMA update method, laminar and Spalart-Allmaras, written as v2412 writes it (`alpha`, `aTilda`, `signedDistances`, `uniform/topOVars` of class `levelSet`, the MMA `uniform/updateMethodDict`, iso-surfaces of the zero level set); new `levelSet2D` case in the `adjointTopologyV2412` gate.
- The `stepRamp` Function1 and the dictionary form of `constant` whose value sits under the entry's own name (`value constant 0.538;` in a sub-dictionary).
- adjointOptimisationFoam (v2412 cases): porosity-based topology optimisation with Spalart-Allmaras: `topOSource` on `nuTilda`, the `advectionDiffusion` wall distance and the adjoint `nuaTilda` and `da` equations with their topology sensitivities, and `adjointOutletNuaTildaFlux`; several adjoint Spalart-Allmaras solvers on one primal solver (the massConstr and uniformity tutorials); new `sa2D` and `saMass2D` cases in the `adjointTopologyV2412` gate.
- The OpenFOAM v1912 avalanche module: `vela slopeMesh`, `vela releaseAreaMapping` and the faSavageHutterFoam solver (shallow granular flow with the MuI, Voellmy, kt, ManningStrickler, DarcyWeisbach and PoliquenForterre friction models, Erosionenergy, Front, Medina and Ramms entrainment, Stoppingprofile deposition). The module's simpleslope and entrainment tutorials match v1912 without building the module. New CI gate `avalanche`.
- `vela blockMesh` on OpenFOAM 13 cases writes OpenFOAM 13's log and mesh: arcs in both forms, `-mesh`, `-noClean`, `verbose`, `writeOptionalEntries`, `internal` and mapped patch entries, and cyclics with the transform OpenFOAM 13 computes on the block topology and its face order; identical on all 159 OpenFOAM 13 tutorial blockMeshDicts that run here (gate `blockMesh13`).
- `vela blockMesh` on OpenFOAM v2412 cases prints v2412's log (topology statistics, default-patch warnings, merge passes, block cell sizes, mesh summary) and writes cyclicAMI/cyclicACMI patches with v2412's AMI entries and mapped patches with `sampleWorld`/`sampleDatabase`; gate `blockMesh2412` now compares the log too.
- Dictionaries of OpenFOAM v2412 cases accept a top-level `#message` directive (printed with its file and line, as v2412 does), and v2412 utilities print "profiling initialized" when the controlDict has a `profiling` dictionary.
- `vela blockMesh` on OpenFOAM v2412 cases projects onto spheroids (a `sphere` geometry with a vector `radius`) as v2412 does, and `#eval` reads `$[(vector) name]` casts; the spheroidProjected and spheroid7Projected tutorials are identical (gate `blockMesh2412`, new "spheroid" case).
- `vela blockMesh` on OpenFOAM v2412 cases projects vertices, edges and faces onto `triSurfaceMesh` geometries (STL/OBJ in constant/geometry) as v2412 does; the NACA4412 and aerofoilNACA0012 blockMesh meshes are identical (gate `blockMesh2412`, new "trisurf" case).
- `vela blockMesh` on OpenFOAM v2412 cases (controlDict banner `v2412`) gives v2412's points bit for bit: arcs about an origin (`arc a b origin [rMultiplier] (x y z)`), v2412's three-point arc, reversed curved edges with the inverse grading, the `grading` keyword (or none) with 1, 3 or 12 entries, and points written with at least 10 digits; identical on the arc-origin tutorials (gate `blockMesh2412`).
- Dictionaries read OpenFOAM v2412's forms: `${{ expr }}`, `${name:-default}` / `${name:+alternative}`, `-$var`, and `#if` / `#ifeq` / `#elif` / `#else` / `#endif`; in a v2412 case `$variables` enter `#eval` and `#calc` at 16 digits, as v2412 expands them.
- `vela blockMesh` on v2412 cases also reads integral floating-point cell counts (`#eval round(...)`), `(<block> <face>)` patch faces, and the `prescale` / `transform` (origin + axisAngle) / `scale` point transforms; the angledDuct tutorials are identical.
- `vela blockMesh` projects edges with OpenFOAM's iterative arc-length correction on v2412 cases too; gate `blockMesh2412` gains two projection cases.
- `cavitatingDyMFoam`: cavitatingFoam on a moving mesh (`dynamicMotionSolverFvMesh`), with OpenFOAM v1912's mass-flux `correctPhi` and the mesh-motion part of its pressure equation. Validated against v1912 on the throttle tutorial translating, RAS and laminar (~2e-10). With vapour present the pressure next to the cavity edges still differs (~3e-5 in the first step, up to ~1e-2 after a few); the run reports this as an approximated notice.
- `vela changeDictionary` on OpenFOAM v2412 cases: v2412's log (the
  replacements, patch groups, the merged boundary printed as `fieldDict:`,
  per-file loading and merging lines, the missing-field warning) and files
  in v2412's spaced form, written with the controlDict's compression. Gate
  `changeDictionary2412`; all 6 tutorial calls the sweep reaches are
  identical.
- `vela checkMesh -allGeometry -allTopology` (OpenFOAM v1912): edge statistics, zip-up, face-face and internal-face cell checks, face tets, edge lengths, point nearness, face angles, flatness, cell determinant, concave cells, face weights and volume ratio, with the same sets as OpenFOAM.
- `vela checkMesh -allGeometry` on meshes with cyclic patches: cyclic faces count with the cell across (face tets, determinant, weights, volume ratio), as in OpenFOAM.
- `vela checkMesh -allGeometry` handles cyclicAMI meshes: it logs each AMI couple as OpenFOAM does and writes the weight sums of both sides to postProcessing/checkMesh (v1912 and v2412 names), and AMI faces no longer count as internal in `-allTopology`'s cell counts.
- `vela checkMesh -noZero`, and OpenFOAM's "No time specified or available, selecting 'constant'" warning when no time is selected.
- `vela checkMesh` on OpenFOAM v2412 cases checks every selected time whose mesh changed (with v2412's "Number of patches has changed" warning) and writes `nonManifoldPoints` in v2412's order.
- `vela checkMesh` on OpenFOAM v2412 cases prints v2412's report: the option list under "Check mesh...", the whole-boundary `".*"` row, pointZones, multi-zone sets with `-allTopology`, and old-style fvSolution solver entries in their new form.
- `vela checkMesh -writeAllFields` and `-writeFields` with any of OpenFOAM v2412's mesh-quality fields (faceWeight, skewness, cellDeterminant, aspect ratios, cellShapes, volumes, tet and pyramid volumes, cellRegion, wallDistance, cellZone, faceZone), plus `-time` / `-latestTime` (moved points included).
- `vela checkMesh -writeFields '(nonOrthoAngle)'` writes the per-cell non-orthogonality field as OpenFOAM v1912 and v2412 do.
- OpenFOAM v2412 `selection` in the `cloudInfo` function object: totals over the chosen parcels.
- Coded function objects can write their own files (`OFstream`, `autoPtr`, `PtrList`, `mkDir`, `time().globalPath()`) and read face data: `faceZones()` with `flipMap()`, `magSf()`, `fvc::interpolate`, face fluxes of the run (`alphaPhi.<phase>` in OpenFOAM 13 incompressibleVoF), `slicedSurfaceScalarField::splice()`, `g`, `fvc::domainIntegrate`. OpenFOAM 13's parshallFlume monitor runs and the tutorial matches OpenFOAM 13 after its first step.
- Coded function objects: `wordRes`, sub-dictionaries (`optionalSubDict`, `subDict`), `codeContext()`, `Log`, `volField::New` with zeroGradient patches and `cellZones().selection()`; entries of sub-dictionaries are data for the code and no longer reported as unread (the v2412 rotatingFanInRoom relVelocity object runs).
- Coded `Function1` and `PatchFunction1` entries (OpenFOAM 13 and v2412 `type coded`), compiled like the coded conditions: OpenFOAM 13's pitzDailyPulse inlet, v2412 squareBendLiq's `massFlowRate` and twoPhasePachuka's inlet (with `Function1<T>::New` of its own dictionary) now run. `VELA_ALLOW_SYSTEM_OPERATIONS=0` refuses them like the other coded entries, and docs/coded.md now says plainly that running a case with coded entries runs its code.
- A coded `PatchFunction1` `h` in `externalWallHeatFluxTemperature` (mode coefficient), whose code may look up the wall's own temperature, as in v2412's poolEvaporation tutorial.
- Coded function objects: `fvc::grad` of a field of the run, `symmTensor` (`symm`, `twoSymm`, OpenFOAM's `mag`), `tensor` magnitudes and `volScalarField::New`; OpenFOAM 13's mixerSRF `strainRate` matches OpenFOAM 13 (relative 7e-12).
- Coded function objects can take `fvc::grad` of fields they make themselves (patches as calculated, the `grad(<name>)` scheme), write `volTensorField`s, see the patch face centres in `mesh().C()` and test `isA<emptyFvPatchField<Type>>`; dividing fields now divides their dimensions (it kept the first operand's). `vela postProcess` runs the controlDict functions when no `-func` is given (reading no fields, as OpenFOAM does) and takes `-constant`; `readFields` loads fields that appear after it was made (OpenFOAM v2412's skewnessCavity).
- Coded function objects can make fields and keep them in the run (`IOobject::REGISTER`, `regIOobject::store`) and find them again on later calls; `IOobject::AUTO_WRITE` ones are written at write times, before the function objects execute, as OpenFOAM does (OpenFOAM v2412's planeChannel `productionRate`). The coded interface also gains `&&` and tensor inner products, `sqr`/`pow3` of dimensions, `dimensionedScalar(dims, Zero)` and `volSymmTensorField` lookups (null when the run has none).
- `vela createBaffles` with an OpenFOAM 13 dictionary: OpenFOAM 13's log, compact owner note and field forms (Function1 dictionaries such as a uniformTotalPressure table, fanPressureJump); TJunctionFan is identical to OpenFOAM 13.
- `vela createBaffles` on OpenFOAM v2412 cases: v2412's log (fields per
  class, zone indices, baffle patches, the empty-patch warning) and v2412's
  written forms of `fan` and `fanPressure` patch fields. Gate
  `createBaffles2412`; all 8 v2412 tutorial calls that run are identical.
- `vela createNonConformalCouples`: OpenFOAM 13's createNonConformalCouples for cyclic couples (untransformed, rotational or translational), `nonConformalMappedWall` couples between regions and `-fields` (fanPressureJump couples; Function1 entries in OpenFOAM 13's dictionary form) and original patches that touch a rotational cyclic (synchronised across it), in the two-patch and dictionary forms: the patch intersection and stitcher logs, the boundary, `constant/fvMesh/polyFaces` and the fields match OpenFOAM 13 on fourteen tutorials (impeller included) (misalignedDuct: fields across regions); gate `createNonConformalCouples13`.
- `vela createPatch` on OpenFOAM 13 cases follows OpenFOAM 13: `patches` as a dictionary, faces from zone generators (`constructFrom zone`), no `pointSync`, overwrite by default with `-noOverwrite`, and its log; `vela createZones` gains the `patch` and `normal` face generators (gate `createPatch13`).
- `vela createPatch` on OpenFOAM v2412 cases follows v2412: its log
  (patchSet warnings, Adding/Repatching/Writing lines), names matched
  through patch groups, every empty patch removed, a repatched face kept
  in only its first faceZone and zones sorted. The mesh is written with at
  least 10 digits in every dialect. Gate `createPatch2412`.
- `vela setsToZones` on v2412 cases takes the sets in name order, as
  v2412 does. Gate `setsToZones2412`.
- `vela createZones` takes `-region` and reads `-dict` as OpenFOAM 13 does, and adds the `intersection` and `remove` generators and the `disk` and `cylinder` surfaces. Dictionaries accept OpenFOAM 13's `$<file>!<keyword>` variables, which read a value from another file. The createZones calls of simpleRushtonMRF, coolingSphere, circuitBoardCooling and heatExchanger now match OpenFOAM 13.
- `vela cumulativeDisplacement` writes each time's point `displacement` from the `constant/` mesh and its `normalDisplacement` along the initial boundary normals, matching OpenFOAM v1912's cumulativeDisplacement (adjoint shape optimisation post-processing).
- `vela decomposePar` decomposes OpenFOAM 13 meshes with non-conformal couples as OpenFOAM 13 does: `nonConformalProcessorCyclic` interfaces between every pair of processors holding the couple's original patches, per-processor `constant/fvMesh/polyFaces`, and the fields' values across the couples (mixerVesselHorizontal2DParticles and rotatingCube identical). The solvers keep reading couples as cyclicAMI pairs.
- `vela decomposePar -fields` on OpenFOAM 13 cases: fields decomposed onto the existing processor meshes as written, `-noFields` with `-allRegions`, and OpenFOAM 13's patch-group clash warning in decomposePar and reconstructPar logs (gate `foundationParRegions`; the rivuletPanel tutorial step is identical).
- `vela decomposePar` on OpenFOAM v2412 cases runs as v2412's: its log, coefficient lookup, rotation, file forms, `-region`/`-copyUniform`/`-no-sets`, linked uniform directories, and `preservePatches`/`preserveFaceZones`/`refinementHistory` constraints with the simple and hierarchical methods (gate `decomposePar2412`).
- `vela decomposePar -allRegions` on OpenFOAM v2412 cases (regions of `constant/regionProperties`, per-region `regions` entries), sets in v2412's hash-table order, and generic patch fields written token by token as v2412 writes them.
- `vela decomposePar` on OpenFOAM v2412 cases splits a `refinementHistory` per processor as v2412 does (clone and compaction, ASCII and binary).
- `vela decomposePar` on OpenFOAM v2412 cases splits a Lagrangian cloud of the decomposed time per processor as v2412 does (ASCII coordinates and fields).
- `vela decomposePar` on OpenFOAM v2412 cases splits the finite-area mesh and its area fields as v2412 does (`-no-finite-area` skips it); planeTransport, pitzDailyWithSprinklers and drippingChair decompose identically.
- `vela decomposePar` on OpenFOAM v2412 cases splits a moved mesh as v2412 does: points from the latest time up to the start time, the constant points in each processor's constant and the moved ones at their time (twoSimpleRotors from its latest time decomposes identically).
- decomposePar decomposes v2412's `permeableAlphaPressureInletOutletVelocity` and `prghPermeableAlphaTotalPressure` fields (damBreakPermeable decomposes identical to OpenFOAM v2412).
- `vela decomposePar -fileHandler collated` on v2412 cases writes `processors<N>/` decomposedBlockData files as v2412 does (iglooWithFridgesDirectionalRefinement identical); `-fileHandler uncollated` is accepted.
- decomposePar evaluates and writes v2412's atmosphericModels inlet conditions (atmBoundaryLayerInletVelocity/K/Epsilon/Omega; turbineSiting identical).
- Utilities write csvFile Function1 entries on v2412 cases (chokedNozzle decomposes identical).
- `vela decomposePar` on v2412 cases decomposes codedFixedValue patch fields (v2412's `Using dynamicCode for ...` line, the written form type, value, name, code entries); the library must already be compiled in `dynamicCode/`. Coded Function1s are refused (decomposePar runs their code).
- Decomposed multi-region runs: `useImplicit true` coupled walls (OpenFOAM v2412's one energy matrix per processor; both sides of every implicitly coupled face must be on the same processor, as v2412 requires, otherwise the case is refused by name), and viewFactor radiation (each processor's `F`/`globalFaceFaces` from `viewFactorsGen -parallel`; the global radiosity system is solved on every processor). Regions with no cells on a processor (the tutorials that decompose before `splitMeshRegions`) now run.
- Decomposed runs now support `humidityTemperatureCoupledMixed` walls (OpenFOAM v2412's windshieldCondensation box matches on 2 and 4 processors, also when the two sides of the wall are on different processors).
- Decomposed (`-parallel`) runs now support `solarLoad` radiation (shading and reflected rays search the opaque faces of every processor, as OpenFOAM's distributed surface) and `thermalInertia true` on coupled walls; OpenFOAM v2412's externalSolarLoad tutorial matches on 2 and 4 processors.
- `vela delaunayMesh` prism layers can end: where a layered patch meets one with other layers or none, where the layers would be cut back below 20% of their thickness, and at sharp edges where a column would lean more than 75 degrees off its triangles, the columns collapse to the wall point. The prisms there are merged into one cell per column. Such meshes used to be refused, so layers can now go on parts of a surface. The layered wrapped motorBike now meshes (3.78M cells).
- `vela delaunayMesh`: prism layers on chosen patches (`layers { <patch> { nLayers; firstLayerThickness; expansionRatio; } }`), with the thickness cut back where there is no room (docs/delaunay-mesh.md).
- docs/example-messy-cad.md: a worked example from messy CAD to a drag coefficient (surfaceWrap, delaunayMesh with prism layers, velaSimple), cross-checked against polyHexcoreMesh on the same wrapped surface.
- `vela extrudeMesh` on OpenFOAM 13 cases: the `path` extrusion model along an OBJ polyline, as in the spiralPipe tutorial (gate `extrudeMesh13`).
- `vela extrudeMesh` on OpenFOAM 13 cases: the `extrudeModel` sub-dictionary, OpenFOAM 13's wedge and `plane` models, the collapse of a wedge's edges on its axis, `-dict` names in `system/`, and OpenFOAM 13's log and `addedCells` set (gate `extrudeMesh13`).
- `vela extrudeMesh` on OpenFOAM v2412 cases: v2412's log, the addedCells
  set in v2412's hash order, and `constructFrom surface` from legacy VTK
  surfaces with v2412's VTK reader log and `<constant>` names. Gate
  `extrudeMesh2412`; all 7 v2412 tutorial calls that run are identical
  (the three overset cylinder meshes and the NACA0012/climbingRod
  extrusions).
- `vela extrudeToRegionMesh` reads OpenFOAM 13 dictionaries: `patches` as well as `faceZones`, the `extrudeModel` sub-dictionary, `intrude`, and the coupling patch names and types (`patchNames`, `regionPatchTypes`, `regionOppositePatchNames`, ...). Logs and meshes match OpenFOAM 13, including the film tutorials' generic `filmWall`/`mappedFilmSurface` patches and face zones kept through `adaptMesh` (gate `extrudeToRegionMesh13`).
- `filmPyrolysisVelocityCoupled` for the gas velocity of fireFoam on a film-covered pyrolysis panel (the film's
  surface velocity where wet, the panel's outgassing elsewhere), validated against OpenFOAM v1912 on the
  flameSpreadWaterSuppressionPanel tutorial.
- `vela foamPostProcess` is OpenFOAM 13's foamPostProcess: function objects on existing times with OpenFOAM 13's log forms, and OpenFOAM 13's `sets` function object (`lineUniform`, `lineFace`, `lineCell`, `lineCellFace`; cell and cellPoint interpolation; raw files), identical to OpenFOAM 13 on synthetic cases and the plateHole tutorial.
- `vela foamPostProcess` writes OpenFOAM 13's `probes` file form, and the OpenFOAM 13 `zeroInletOutlet` boundary condition is read; the roomResidenceTime tutorial's probes are identical to OpenFOAM 13.
- `vela foamSetupCHT` (OpenFOAM 13's foamSetupCHT): region files from `templates/`, `system/regionSolvers` and the `-nonConformalCouples` template, matching OpenFOAM 13 (coolingSphere); gate `foamSetupCHT13`.
- `vela foamToSurface` writes the boundary of a mesh as an OBJ or ASCII STL surface (`-scale`, `-tri`, time selection), matching OpenFOAM v1912's foamToSurface log and file.
- OpenFOAM v2412's `liquidEvapFuchsKnudsen` phase change (water condensing on and evaporating from salt particles), `volumeUpdateMethod updateRhoAndVol`, and reactingMultiphase parcels without `rho0` (density from the composition). v2412's rectangularChannel tutorial now runs and matches v2412 to round-off. Gate `fuchsKnudsenV2412`.
- `icoReactingMultiphaseInterFoam` runs OpenFOAM v2412 cases with v2412's
  rules: alpha sub-cycles around the whole phase-system solve, no continuity
  solve in the PIMPLE loop and the energy equation before the momentum
  equation, implicit latent heat, `includeVolChange`, the
  `kineticGasEvaporation` model and tabulated (`icoTabulated`,
  `hTabulated`, `tabulated`) thermo. It also runs on moving meshes and with
  more than one outer corrector. The v2412 mixerVesselAMI2D and
  solidMelting2D tutorials match OpenFOAM v2412 to 1e-10 (gate
  `icoReactingV2412`).
- Point interpolation in v2412 cases adds the contributions from across a
  cyclicAMI, as OpenFOAM v2412 does.
- interIsoFoam in the OpenFOAM v2412 dialect (`reconstructionScheme`) now runs on cyclic patches, moving meshes and
  refining meshes (`dynamicRefineFvMesh`), as v2412 does: isoface fluxes and the plicRDF stencil reach across cyclic
  pairs, the advection on a moving mesh uses the sub-cycle volumes, `<alpha>_0` is written with alpha sub-cycles, and
  on a refining mesh the interface is reconstructed before every mesh update and alpha is rebuilt from the mapped
  PLIC planes. plicRDF's first planes now come from the start mesh. Matches v2412's damBreakWithObstacle,
  sloshingTank2D and discInConstantFlowCyclicBCs tutorials to round-off.
- `interfaceHeight` function object (OpenFOAM v2006 and later), as v2412 writes it.
- `vela makeFaMesh` on OpenFOAM v2412 cases follows v2412's finite-area layout: the definition in `system/finite-area` (or `system/`, or `-dict`), neighbour-only boundary entries, `emptyPatch` / `-empty-patch`, a named `defaultPatch`, regular expressions in `polyMeshPatches`, binary output and v2412's log, written to `constant/finite-area/faMesh`; identical on all 14 v2412 tutorials that run it (gate `makeFaMesh2412`).
- `vela mapFields` without `-consistent` on OpenFOAM v2412 cases: maps the
  volume fields both cases have as v2412 does with an empty
  system/mapFieldsDict, renames the target's surface and point fields
  `.unmapped`, and maps a Lagrangian cloud parcel by parcel, with v2412's
  log. v2412's mixed patches now write their `source` entry. Gate
  `mapFields2412`; the hopper tutorial's call is identical.
- `vela extrudeToRegionMesh`, `vela mergeOrSplitBaffles` and `vela
  collapseEdges` follow OpenFOAM v2412 on v2412 cases: the extrudeModel log,
  uniform mapped offsets, wall-only groups of constructed mapped walls,
  v2412 list layouts, untouched set files and the retired-point order of
  collapseEdges. Gate `meshTidy2412`.
- `vela mirrorMesh` on OpenFOAM v2412 cases prints v2412's log (the
  `-dict` file's name). Gate `mirrorMesh2412`; all 3 v2412 tutorial calls are
  identical.
- OpenFOAM v2412 moving `coneNozzleInjection`: `position` and `direction` tables, the injector velocity added to the parcels, and `t0` in the cloud's OutputProperties (movingInjectorBox runs and matches v2412).
- `mappedMixedField` with `sampleDatabase true` and the `syncObjects` function object (OpenFOAM v2412 multi-world loose coupling): each world sees its neighbours' values of the previous time step. The multiWorld1 and multiWorld2 tutorials' database runs match v2412 to 1e-15.
- `VELA_NATURAL_DIC_BLOCKS` (CPU builds): the natural-order DIC/DILU in parallel over contiguous index ranges (`threads`, `nN` ranges or ranges of N cells), faces between ranges left out as in a decomposed OpenFOAM run; one range per thread made PCG with DIC 1.2x to 10x faster than the multicolour order on 4 threads.
- `VELA_NATURAL_DIC=1` (CPU builds, opt-in): the `DIC`/`DILU` preconditioners use OpenFOAM's natural-order factorisation instead of the multicolour one, with OpenFOAM's iteration counts; faster on one core and on small or stretched meshes (v2412 adjoint sbend: about 150 instead of 570 PCG iterations per p solve). The default is unchanged.
- `VELA_NATURAL_DIC=1` (CPU builds) now also runs the `GaussSeidel`/`symGaussSeidel` sweeps of `smoothSolver` in natural cell order, as OpenFOAM: pimpleFoam pitzDaily (49k cells) U, k and epsilon solves take OpenFOAM's sweep counts instead of about twice as many.
- The `cellCoBlended` interpolation scheme (`cellCoBlended <Co1> <scheme1> <Co2> <scheme2>`), as OpenFOAM 13 defines it: scheme1 below the cell Courant number Co1, scheme2 above Co2, and a linear blend between them. Gate `foundationCellCoBlended`.
- OpenFOAM 13 chemistry: every reaction rate form (third-body, Lindemann/Troe/SRI fall-off and chemically activated, LandauTeller, Janev, powerSeries, non-equilibrium reversible), OpenFOAM 13's full analytic jacobian over mass fractions, temperature and pressure, each reaction's `Tlow`/`Thigh` temperature clipping, and the `ode` solver with `seulex` (gate foundationChemistry13).
- OpenFOAM 13 chemistry with `reduction` (DAC) and `tabulation` (ISAT), as the `*_GRI_TDAC` tutorials use: the reduced mass-fraction system with OpenFOAM 13's jacobian, and ISAT over (Y, T, p, deltaT) (gate foundationChemistry13).
- OpenFOAM 13 chemistry for Foundation cases: `chemistryModel` with `EulerImplicit` on the mass fractions from the old-time state (fast or exact jacobian), OpenFOAM 13's chemical time scale for PaSR and the `PaSR:kappa` field. The gate `foundationReverseBurner` now burns.
- OpenFOAM 13 `vela createNonConformalCouples -mesh <name>` skips regions without a mesh there (their couple sides and error patches are left out, "Nothing to be done" when none is found), and OpenFOAM 13 `mappedWall` patches accept `method` and `moveUpdate`: the multiRegion CHT engine2Valve2D `Allmesh serial` matches OpenFOAM 13 file for file; gate `meshPath13` covers both.
- OpenFOAM 13 cloud functions `volumeFraction`, `massFlux`, `numberFlux` and
  `volumeFlux`.
- OpenFOAM 13 cloud-function fields (`cloud:alpha`, `cloud:massFlux`, `cloud:numberFlux`, `cloud:volumeFlux`) in incompressibleDenseParticleFluid runs are visible to `volFieldValue` and `surfaceFieldValue`, as in the injectionChannel tutorial's `volIntegrate` and `patchFlowRate`/`faceZoneFlowRate` functions.
- OpenFOAM 13 `surfaceFieldValue` operation `orientedSum`. In OpenFOAM 13 cases a faceZone's values are signed by its flipMap only in `orientedSum`, and the file header has OpenFOAM 13's `Selection` line.
- OpenFOAM 13 coded function objects: `$variables` of the dictionary in the code (as OpenFOAM 13 expands them), `#include "constants.H"` (physical constants as the run uses them), tensors (`I`, `sqr(vector)`, `&`), include-only `codeOptions` and `codeFields` are read; the diffuserIntake tutorial now matches OpenFOAM 13.
- OpenFOAM 13 `age` and `comfort` function objects (mean age of air with
  optional diffusion; PMV, PPD and draught rating to EN ISO 7730), and the
  `zeroInletOutlet` boundary condition. The hotRoomComfort tutorial now runs
  and matches OpenFOAM 13.
- OpenFOAM 13 `compressibleMultiphaseVoF` cases (damBreak4phaseLaminar) run
  with the module's own forms: `phaseProperties` with
  `physicalProperties.<phase>`, the mixture density formed from the phases
  after the alpha, temperature and pressure steps, the continuity error in
  the momentum and temperature equations, and `vDot.<phase>` fields. Gate
  `foundationCompressibleMultiphaseVoF`.
- OpenFOAM 13 `cutLayerAverage` function object (`#includeFunc graphCutLayerAverage`): volume averages
  of fields in graded slabs along a direction, with cells cut by the slab planes, serial and decomposed.
- OpenFOAM 13 `cutPlane` surface (`#includeFunc cutPlaneSurface`): cut polygons of the cells (or of a cell
  zone) by a `pointAndNormal`, `embeddedPoints` or `planeEquation` plane, with cell values or `cellPoint`
  values at the points, written as OpenFOAM 13's legacy `.vtk`, serial and decomposed (processor points merged).
- `$<file>!<keyword>` variables and `$FOAM_CASE` inside `${...}` in
  dictionaries.
- OpenFOAM 13 `incompressibleDriftFlux` cases run with that version's own algorithm (alpha predictor and MULES limiter, drift velocity from the mixture acceleration with `Vc`, alpha diffusion solve, initial flux correction). The dahl, tank3D and mixerVessel2DMRF tutorials match OpenFOAM 13; new gate `foundationDriftFlux`.
- OpenFOAM 13's legacy `dsmcFoam` and `dsmcInitialise` (`vela -solver dsmcFoam` on a case with no `application`): OpenFOAM 13's random draws, particle locating, number reading and `positions` files, so all four dsmcFoam tutorials match OpenFOAM 13 parcel for parcel in serial; `fieldAverage` accepts OpenFOAM 13's bare field list and `caseDicts/functions/fields/fieldAverage.cfg` is built in. Gate `foundationDsmc` compares 3-D, 2-D and periodic cases with stored OpenFOAM 13 results.
- OpenFOAM 13 XiFluid/kivaTest runs: the `cylinderHeadPoints` zone generator, zone generators with `moveUpdate yes` (checked after every motion), OpenFOAM 13's `setTimeStep` function object (crank-angle table, only with `adjustTimeStep` off) and `leanInhomogeneousMixture`; it matches OpenFOAM 13 to 2e-7 through ignition with upwind schemes (gates `foundationMultiValveEngine` case "head", `foundationXiFluid` case "lean").
- OpenFOAM 13 engine foamMultiRun cases (multiRegion/CHT/engine2Valve2D) now run up to their first mesh swap: the engine user time in every region, moving solid regions with any single mover, `mappedWall` with `method intersection` (area-weighted temperatures over the overlapping faces), the Function1 types `repeat` and `crankConnectingRodMotion`, `scale` with `xScale`, units on `constant`, `table` with `format csv`, and `$<file>!<path>` dictionary references. The tutorial matches OpenFOAM 13 to about 1e-7 over its first 10 CAD (gate `foundationEngineRegions`). A `meshToMesh` topology changer in a region is refused.
- OpenFOAM 13's `externalCoupledTemperature` condition with its own coupling settings (`commsDir`, `file`, `initByExternal`, `log`) now exchanges `<commsDir>/<file>.out` and `.in` with the external program before each energy equation on single-region fluid cases (fluid/externalCoupledCavity); before, those settings were unread and the run had no coupling.
- OpenFOAM 13's `fluidMaxDeltaT` function object (XiFluid/engine2Valve2D): the adjustable time step is limited by maxCo and maxDeltaT given as Function1s of (crank-angle) time; the time steps match OpenFOAM 13's (gate `foundationMultiValveEngine` case "maxDeltaT").
- OpenFOAM 13 Function1 forms: `sine`/`square` with Function1 amplitude and
  level (vectors too) and `start`, `coded` Function1s, and
  `pressureInletOutletVelocity tangentialVelocity` as a Function1.
- OpenFOAM 13 `solver functions` with `subSolver incompressibleFluid`: the flow fields are read and kept, only the function objects run and only their output is written (pitzDailyScalarTransport). Also the `#includeFunc scalarTransport(...)` template, coded function objects executing at the start, `max`/`min` of volume fields and `Time::writeAndEnd()` in coded code (coded ABI 6). Gate `foundationFunctions` against stored OpenFOAM 13 results.
- OpenFOAM 13 `solver functions` with a colliding cloud (`#includeModel clouds`, hopperInitialState and hopperEmptying): OpenFOAM 13's write-before-move order, tet-by-tet particle locating, collision sub-cycles over step fractions, barycentric `positions` files, wall-contact geometry, collision sub-cycles on moving meshes. `vela mapFieldsPar` maps OpenFOAM 13 clouds (and runs without `-consistent` when `patchMap` and `cuttingPatches` are empty and no field needs mapping). Gate `foundationHopper` against stored OpenFOAM 13 results.
- OpenFOAM 13 laminar `generalisedNewtonian` with `CrossPowerLaw`, and the
  PIMPLE `transportPredictionFirst`/`transportCorrectionFinal` controls.
- OpenFOAM 13 surfaceFieldValue accepts a zone generator in place of a faceZone name (`faceZone { type box; ...; zone { type patch; patch lid; } }`), and createZones gains OpenFOAM 13's `patch` zone generator (the faces of the named patches or patch groups).
- Dictionaries: OpenFOAM 13's `#ifeq a b` / `#else` / `#endif` (variables
  expanded, numbers compared as numbers), and `$<file>!<keyword>` with a
  relative file is looked up next to the top-level file (OpenFOAM 13's
  cylinder tutorial: `$fvSchemes!ddtSchemes/default`).
- OpenFOAM 13 `#includeFunc` reads any configuration file from the case's
  `system` directory or `$FOAM_ETC/caseDicts/functions`, with OpenFOAM 13's
  argument rules (it matched `foamDictionary -expand` on all 93 tutorials
  that use it). Earlier every template but `fieldAverage` and
  `scalarTransport` was skipped with only a warning, so `-strict` did not
  report the missing function objects.
- OpenFOAM 13 function objects `Qdot`, `specieFlux`, `specieAdvectiveFlux`,
  `specieDiffusiveFlux`, `bXiProgress`, `time`, `uniform`, `tr`, `multiply`
  and `layerAverage` (channel395's averaged profiles match OpenFOAM 13).
- OpenFOAM 13 `incompressibleFluid` cases with local time stepping (`ddtSchemes { default localEuler; }`, such as `pitzDailyLTS`) now run: the per-cell time step from `maxCo`, `maxDeltaT`/`minDeltaT`, `rDeltaTSmoothingCoeff` and `rDeltaTDampingCoeff`, written as `rDeltaT`. Gate `foundationLts`; `pitzDailyLTS` matches OpenFOAM 13 to round-off.
- OpenFOAM 13 cases: the `interfaceCompression` boundary condition for phase fractions (a fixed value of 1 where the face cell's fraction is at least 0.5, else 0).
- OpenFOAM 13 `interfaceHeight` function object (cellPoint or cell alpha
  along a line in the direction of gravity, `liquid`, height.dat and
  position.dat in OpenFOAM 13's layout, written at the start). The wave and
  forcedUpstreamWave tutorials now run under `-strict`.
- OpenFOAM 13's new Lagrangian library as the `kinematicParticleCloud` and `cloudAge` function objects (the TJunction tutorial's cloud): `patchInjection`, `SchillerNaumannDrag`, linear tracking, `escapeVelocity`/`reboundVelocity` walls, `distribution` size sources, plus the `LagrangianDistribution` and `cloudSurfaceDistribution` function objects. Particles and distribution files match OpenFOAM 13 exactly in the new `foundationLagrangianCloud` gate.
- OpenFOAM 13 `mappedInternal` patches (offsetMode direction or none) and
  the `mappedInternalValue` condition (the cell values at the offset
  points, with `average`): pitzDailyLESDevelopedInlet runs.
- OpenFOAM 13's legacy `mdFoam` and `mdEquilibrationFoam` (`vela -solver
  mdEquilibrationFoam` on a case with no `application`): molecules are read
  from and written to OpenFOAM 13's barycentric `positions` files, so the
  periodicCubeArgon and periodicCubeWater tutorials run and match OpenFOAM
  13. Gate `foundationMd` compares 200 steps of both solvers with stored
  OpenFOAM 13 results.
- OpenFOAM 13's membrane conditions: `semiPermeableBaffleMassFraction` (flux limited by the diffusion on both sides of a `mappedWall` baffle pair), `specieTransferVelocity` and `specieTransferTemperature`; the multicomponentFluid `membrane` tutorial matches OpenFOAM 13 to 1e-11 with tight solvers. New gate `foundationMembrane`.
- OpenFOAM 13's `-mesh <name>` (meshes in `constant/meshes/<name>`) in `vela mirrorMesh`, `transformPoints`, `createBaffles`, `splitBaffles`, `createPatch` and `createNonConformalCouples` (added patches, no stitching), and OpenFOAM 13's `vela mergeMeshes -mesh <m> -addMeshes '(...)'` form (also `-addRegions`, `-addMeshRegions` and the case lists): the engine2Valve2D mesh pipeline (23 meshes) matches OpenFOAM 13 file for file; gate `meshPath13`.
- OpenFOAM 13 dictionaries: `#calc` on `$<file>!<keyword>` and the "Expanding #calc" log lines; mirrorMesh reads the plane entries beside `planeType`.
- OpenFOAM 13's `meshToMesh` topology changer now also runs in `fluid` and `XiFluid`, with crank-angle swap times under an engine `userTime`, the thermo fields mapped as OpenFOAM 13 maps them, rhoUf rebuilt from rho*U, zonesGenerator zones regenerated and non-conformal couples stitched on each new mesh; XiFluid/engine2Valve2D (multiValveEngine mover) now runs (gate `foundationMeshToMesh`, case "fluid").
- OpenFOAM 13's `meshToMesh` topology changer in `incompressibleFluid` (movingCone): the mesh is swapped for stored meshes at the listed times (with `repeat` or `cycle`), fields mapped by volume and face intersection as OpenFOAM 13 maps them, and the time step lands on the swaps; movingCone matches OpenFOAM 13 through its six swaps (gate `foundationMeshToMesh`).
- OpenFOAM 13 `semiImplicitSource` sources listed in controlDict's `cacheTemporaryObjects` (`<model><field>Su`, e.g. `gradPUSu` in the moodyChart tutorial) are kept for function objects: coded function objects find them with `lookupObject<volVectorField::Internal>`, and `writeObjects` writes them as OpenFOAM 13 does (`tmp<gradPUSu>`, class `volVectorField::Internal`). Coded function objects can also include `fvModels.H`.
- OpenFOAM 13 `fluid`/`isothermalFluid` cases with a `dynamicMeshDict` mover now run on their own (not only as `foamMultiRun` regions): the mesh moves on the first PIMPLE iteration, `gh` follows it, the buoyant pressure corrector makes the flux relative after the `fixedFluxPressure` gradients and corrects `rhoUf`, and `waveSurfacePressure` keeps the start-of-step `zeta`. `potentialFreeSurfaceMovingOscillatingBox` matches OpenFOAM 13 (4e-11 over 20 steps).
- OpenFOAM 13 non-conformal couples between regions now also run on moving meshes in foamMultiRun cases: all regions move, then are stitched again together, the coupled faces' boundary values and condition state are carried across each restitch with OpenFOAM 13's values for newly covered faces, `movingMappedWallVelocity` is read, and wall functions and the near-wall distance include the coupled faces. The multiRegion/CHT notchedRoller tutorial matches OpenFOAM 13 to about 1e-7 over 3 steps (gate `foundationRegionNcc` case "moving").
- OpenFOAM 13's `multiValveEngine` mesh mover (piston on a crank and connecting rod or any motion function, valves with their lift tables and minimum lift, frozen layers, `maxMotionDistance`, `travelInterval`, `cosineScale`, moving and frozen point zones) and the engine user time (`userTime { type engine; rpm|omega ...; }` in controlDict: crank-angle degrees). Validated against OpenFOAM 13 with `fluid` and `incompressibleFluid`; decomposed runs are refused.
- OpenFOAM 13 `incompressibleMultiphaseVoF` cases (the damBreak4phase
  tutorial) run with OpenFOAM 13's numerics: alpha sub-cycles as a function
  of the interface Courant number, OpenFOAM 13's MULES limiter, and no
  turbulence validation at the start. They match OpenFOAM 13 to round-off
  (gate `foundationMultiphaseVoF`).
- OpenFOAM 13 `correctMeshPhi yes` on moving non-conformal couples in `incompressibleFluid`: the mesh flux of the cells at the couples is corrected after each stitch (the `MeshPhi` solve and the sweep back onto the coupled faces), as OpenFOAM 13 does. Serial runs; the gate `foundationNonConformal` gains a rotating case with a non-concentric rotor interface.
- OpenFOAM 13 non-conformal couples with a transform (rotational, translational) are stitched as OpenFOAM 13 does, on static and moving meshes, including original patches that end on cyclics (periodic sectors); gate case of a rotating sector in `foundationNonConformal`.
- OpenFOAM 13 foamMultiRun fluid regions without `p_rgh` now run, as OpenFOAM 13 runs them: not buoyant, solving p with the single-region fluid's equations and ignoring g (they stopped at "cannot find 0/<region>/p_rgh"). misalignedDuct, notchedRoller and the CHT engine2Valve2D have such regions; they still need non-conformal couples between regions.
- OpenFOAM 13 non-conformal couples on static meshes are stitched exactly as
  OpenFOAM 13 stitches them (patch intersection, coupled face areas and
  centres, original-face remainders with edge and error corrections), instead
  of the approximating `cyclicAMI` pair; gate `foundationNonConformal`.
- Jump conditions (`fanPressureJump`, `fixedJump`, ...) on OpenFOAM 13
  non-conformal couples, OpenFOAM 13's wall-cell fractions for epsilon and
  omega wall functions on partly covered walls, and restarts from OpenFOAM
  13 output of stitched cases; gate `foundationNonConformal` gains a fan +
  kEpsilon transient case.
- OpenFOAM 13 non-conformal couples on moving meshes in `incompressibleFluid`
  (pimpleFoam): stitched again after every move with OpenFOAM 13's mapping of
  the face fields and the mesh flux, and the `nonConformalError` faces that
  carry the mesh-flux mismatch (with `movingWallSlipVelocity` on moving
  walls); mixerVessel2D matches OpenFOAM 13 to round-off. Gate
  `foundationNonConformal` gains a rotating case.
- OpenFOAM 13's coupled parcel cloud (`#includeModel parcelCloud`, the fluid/stackPlume tutorial) in single-region `fluid` cases: `flowRateNumber` parcels, `rho`, normal `distributionDiameter`, `gravity`, `turbulentDispersion`, `stickVelocity` walls, and the cloud's cellPoint momentum source in the carrier, applied in the first PIMPLE iteration only as OpenFOAM 13 does. The flow and every particle match OpenFOAM 13 to 1e-13 in the new `foundationStackPlumeCloud` gate.
- OpenFOAM 13 cases: the `particleTracks` cloud function now also runs for reacting clouds (`reactingCloud`), writing the `<cloud>Tracks` samples as OpenFOAM 13 does. OpenFOAM 13 reacting parcels no longer write a `mass0` file, which OpenFOAM 13 keeps for multiphase and spray parcels only.
- OpenFOAM 13's geometric interface schemes `div(phi,alpha) Gauss MPLIC` and
  `Gauss PLIC <scheme>` (damBreak3D), matching OpenFOAM 13 to round-off.
  Gate `foundationPlic`.
- MPLIC and PLIC on moving meshes (planingHullW3's scheme): the interface
  cells are cut in the moved geometry.
- OpenFOAM 13 potentialFoam cases run as OpenFOAM 13 does: `-functionObjects` is accepted and phi is always written; coded function objects can call `boundaryMesh().findIndex`; blockMesh reads the OpenFOAM 13 `arc <a> <b> <angle> (<axis>)` edge form, helical arcs included (potentialFoam/cylinder now matches OpenFOAM 13 exactly).
- OpenFOAM 13 `power` function object (incompressible): the twelve power fields and `power.dat`, matching OpenFOAM 13 to round-off (gate `foundationPower`).
- OpenFOAM 13 `prghCyclicPressure` on p_rgh cyclic pairs (incompressibleVoF
  trayedPipe): each side's jump follows the pressure solution and the owner's
  `rhoInf`. New gate `foundationPrghCyclic` matches OpenFOAM 13 to 1e-14.
- OpenFOAM 13 `reconstruct` function object (`#includeFunc reconstruct(phi)`), and `streamlines` seeded from a
  `boundaryRandom` set (`#includeFunc streamlinesPatch`), with OpenFOAM 13's random seed points; `streamlines`
  tracks fields stored by other function objects (`U=reconstruct(phi)`).
- OpenFOAM 13's `refiner` topology changer with its own rules (cell-value candidates, buffer layers before refining, no refinement on a run's first step, unrefinement of split points with no candidate cell, Uf re-interpolated on the faces a change touched), matching OpenFOAM 13 to 1e-11 on a 3-D dam break; gate `foundationRefiner`.
- OpenFOAM 13 `solidBody` movers together with the `refiner` topology changer (incompressibleVoF): the mesh is refined at its moved points and the motion carries on from the new mesh; sloshingTank3D3DoF matches OpenFOAM 13 to 2e-10.
- OpenFOAM 13 `rigidBodyMotion` movers (one moving body) together with the `refiner` topology changer: new points take their initial positions and weights as OpenFOAM 13's rigidBodyMeshMotion::topoChange gives them, points of weight zero keep the displacement of their hexRef8 master point, and the body continues from its state; floatingObject matches OpenFOAM 13 to 2e-9 over 5 refining steps, and the gate floats a cube in the refined dam break.
- OpenFOAM 13 `foamMultiRun`: a fluid region's `meshToMesh` topology changer is supported. The multi-region solver is rebuilt on the new fluid mesh at the swap, and the solid regions and the couples between regions are stitched again. The faces of `nonConformalMappedWall` couples keep their original faces' values (conformed, mapped and unconformed, as OpenFOAM 13's stitcher does) with no condition evaluated. multiRegion/CHT/engine2Valve2D now runs past its swap at 100 CAD. The flux correction after the swap matches OpenFOAM 13 to 2e-5 and the first steps to about 1e-4. The blowdown after it is round-off chaotic in OpenFOAM 13 too. Gate `foundationRegionNcc` case `swap`: 5.5e-4 -> 8e-10, tolerance 1e-3 -> 1e-8.
- OpenFOAM 13 non-conformal couples between regions of a foamMultiRun case (`nonConformalMappedWall` patches from `createNonConformalCouples`) are stitched as OpenFOAM 13 does, so the multiRegion/CHT misalignedDuct tutorial runs and matches OpenFOAM 13 to round-off (gate `foundationRegionNcc`). Decomposed or transformed region couples are refused.
- OpenFOAM 13 `shockFluid` on moving meshes (a dynamicMeshDict `mover`, run as rhoCentralDyMFoam) with OpenFOAM 13's rules: moving walls keep their values on a move, UEqn and EEqn relax at factor 1, the time step comes from the fluxes before the move. The `meshToMesh` topology changer now also runs in `shockFluid`, with the thermo's fields mapped as OpenFOAM 13 maps them; the movingCone tutorial matches OpenFOAM 13 through its mesh swaps.
- OpenFOAM 13's `externalTemperature` wall condition now runs on single-region fluid cases (for example `fluid/roomHeating`), with its coefficients set from the fluid's effective conductivity before each energy equation; before, it was refused outside multi-region cases.
- OpenFOAM 13 `multicomponentFluid` cases with a single-step combustion model (`infinitelyFastChemistry`, `EDM`, `FSD`, `diffusion`) and buoyancy, such as `smallPoolFire2D` and `smallPoolFire3D`, now run in OpenFOAM 13's forms: the reaction from `combustionProperties`, the fluid module's buoyant pressure corrector, `greyMeanCombustion` absorption, the `mixtureFraction` soot model and OpenFOAM 13's 2-D fvDOM ray weights. Gate `foundationSingleStep` matches OpenFOAM 13 to round-off.
- OpenFOAM 13 steady clouds (`transient no`) with the clouds fvModel and local time stepping, as in the verticalChannelLTS tutorial: the cloud evolves only every `calcFrequency` steps, steady patch injection places the parcels of one second, the injectors and their size distributions go back to their stored state after each evolve while the cloud's random generators carry on, and stochasticDispersionRAS draws from the cloud's generator and standard normal. multicomponentFluid's local time step adds the heat release scale only when `alphaTemp` is below 1 and leaves out the cloud's enthalpy source, as OpenFOAM 13 does. verticalChannelLTS matches OpenFOAM 13 to 1e-9 over its first 12 steps, and the foundationClouds gate has a new steady case.
- OpenFOAM 13 steady buoyant and multi-region heat transfer: steady `fluid` and `foamMultiRun` cases run OpenFOAM 13's PIMPLE-in-SIMPLE-mode loop (stage order, `nCorrectors`, rho relaxation, mass correction, pressure reference), with `thermalBaffle1D<eConstSolidThermoPhysics>`/`<ePowerSolidThermoPhysics>` baffles and the `interRegionHeatTransfer` and `interRegionPorosityForce` fvModels. circuitBoardCooling, heatExchanger, iglooWithFridges and hotRoomBoussinesqSteady now match OpenFOAM 13 (gate foundationSteadyHeatTransfer).
- OpenFOAM 13 steady multicomponentFluid with the clouds fvModel (`steadyState` time derivatives, e.g. `verticalChannelSteady`): OpenFOAM 13's steady iteration (no density equation, the pressure corrector from the relaxed thermodynamic density, gravity only through `buoyancyForce`). New case `steadyState` in the `foundationClouds` gate.
- OpenFOAM 13 `streamlines` in decomposed runs: the tracks are followed on the undecomposed mesh as OpenFOAM 13 follows them across processors (tracks numbered over the processors' seeds in rank order, a track's sub-cycle restarting at a processor face), so the written tracks are OpenFOAM 13's decomposed ones byte for byte. lineUniform seeds; boundaryRandom seeds and processorCyclic patches are still refused in decomposed runs.
- OpenFOAM 13 `streamlines` function object (`#includeFunc streamlinesLine`): tracks from a line of seeds, forward, backward or both, written as OpenFOAM 13's VTK tracks (identical to OpenFOAM 13 on two warped test meshes, gate `streamlinesOF13`).
- OpenFOAM 13 `clouds` fvModel with two clouds (`clouds (coalCloud
  limestoneCloud);`, a thermoCloud as the second): simplifiedSiwek runs and
  matches OpenFOAM 13. OpenFOAM 13's cloud forms are followed: injected
  parcels are not split up by dispersion, stochasticDispersionRAS keeps the
  turbulent velocity in the plane of 2-D cases, a thermoCloud parcel's Cp
  becomes the carrier's first solid's, a reactingMultiphaseCloud parcel's
  Cp is updated before the heat transfer, the species take their `Final`
  solver settings in the last outer corrector, and the radiation is solved
  inside the energy equation.
- OpenFOAM 13 `incompressibleVoF` and `compressibleVoF` cases with
  `simulationType twoPhaseTransport` (a laminar Stokes or Maxwell model per
  phase, as in the two climbingRod tutorials) and the
  `phaseLimitStabilisation` fvModel, matching OpenFOAM 13 to round-off
  (gate `foundationTwoPhaseTransport`).
- OpenFOAM 13 `incompressibleVoF` runs `VoFCavitation` on moving meshes (non-conformal couples included), as the propeller tutorial does: CorrectPhi after the motion keeps the divergence of the absolute flux from before the motion, the alpha predictor's divU adds the mesh flux, and the momentum continuity source takes the old density times V0/V. Overset meshes are still refused.
- OpenFOAM 13 `incompressibleVoF` cases with the `VoFCavitation` fvModel
  (Kunz, Merkle and Schnerr-Sauer, as in the cavitatingBullet tutorial):
  the phase-fraction, p_rgh and momentum sources of OpenFOAM 13's
  divergent two-phase flow, matching OpenFOAM 13 to round-off (gate
  `foundationVoFCavitation`).
- OpenFOAM 13 `VoFClouds` fvModel in a `compressibleVoF` region of a `foamMultiRun` case: a `thermoCloud` on the carrier phase's thermo (`physicalProperties.<carrierPhase>`, `rho.<phase>`/`mu.<phase>` interpolation names) moving with the mixture velocity, evolved once per time step; its `cloudFilmTransfer` parcels go to the film's `filmCloudTransfer`, and a film can now have `filmCloudTransfer` and `filmVoFTransfer` together (multiRegion/film/cylinderVoF). Uncoupled clouds only for now. Gate `foundationVoFClouds`.
- OpenFOAM 13 `VoFFilmTransfer` and `filmVoFTransfer` fvModels: in a
  `foamMultiRun` case a `compressibleVoF` region and a `film` region next to
  each other exchange liquid both ways (the VoF alpha, continuity, p_rgh,
  energy and momentum terms; the film's alpha, energy and momentum terms).
  A film surface (`mappedFilmSurface`) can now face a compressibleVoF
  region, and `zeroInletOutlet` is supported. Matches OpenFOAM 13 to 3e-12
  (film) over 5 steps (gate `foundationVoFFilm`).
- OpenFOAM 13 incompressibleVoF now stitches its non-conformal couples again at every mesh move, as incompressibleFluid and fluid already did, instead of running them as cyclicAMI pairs. A rotating couple with the interface crossing it matches OpenFOAM 13 (gate foundationNonConformal, case vof).
- OpenFOAM 13 incompressibleVoF: a Courant-dependent `nSubCycles` Function1 now takes the interface Courant number of the step's start, before the mesh moves, as OpenFOAM 13's preSolve does. It is also evaluated before the step-start copies, so a step whose count rises above 1 no longer reads an unset copy (it used to crash). incompressibleVoF/mixerVesselHorizontal2D now matches OpenFOAM 13.
- OpenFOAM 13 `compressibleVoF` regions in `foamMultiRun` cases (beside solids, coupled through `coupledTemperature`), run by the module's stages with `nEnergyCorrectors`; the multiRegion/CHT/VoFcoolingCylinder2D tutorial matches OpenFOAM 13 to 1e-8. `vela setFields -region <name>`.
- OpenFOAM 13 waves: `waveAlpha` and `waveVelocity` inlets driven by
  `constant/waveProperties`, the `isotropicDamping` and `verticalDamping`
  fvModels, `pressureInletOutletVelocity` `tangentialVelocity` as a
  Function1 of time (also in `totalPressure` and `prghTotalPressure`),
  `CrankNicolson ocCoeff` as a Function1, and the `waveForcing` fvModel
  (fixed `lambda`, static meshes). The OpenFOAM 13 wave, waveSubSurface
  and forcedUpstreamWave tutorials match OpenFOAM 13 (gate `of13Waves`).
- OpenFOAM 13 `writeForceFields` of the waveForcing, isotropicDamping and
  verticalDamping fvModels: `<type>:scale` and `<type>:forceCoeff` are
  written once in the start time directory (was an ignored setting).
- OpenFOAM 13 `XiFluid` runs on moving meshes (the `multiValveEngine` mover): the mesh moves at the first outer iteration with the compressible correctPhi, the unburnt energy gets the mesh-motion pressure work, and the Gulder and KTS flame-wrinkling models also take their dissipation from `kOmegaSST`. Engine meshes (`constant/engineGeometry`) stay refused for OpenFOAM 13 cases. The 2-D two-valve engine matches OpenFOAM 13 to 4e-14 over 500 steps.
- OpenFOAM 14 case syntax: named dimension sets (`[turbulentViscosity]`, ...), scaled units in dimension brackets, `#print`/`#dump`/`#codeBlock`, `internalField { type zonal; ... }`, `functionalFixedValue` with a zonal value, the renamed `turbulentKineticEnergy`/`turbulentEpsilon`/`turbulentOmega` inlets, `diameterModel { type ...; }`, model coefficients in a dictionary named by the model, `#include "file"(name=value)`, `int()` in `#calc`, GAMG `minCellsPerProcessor`, `cutPlane` without `planeType`, `Gauss cubic <gradient>`, the renamed `massSource` conditions and `reactionProperties`/`reactionModel`. OpenFOAM 14's new chemistry layout (an `ode` solver dictionary, no `chemistryType`) is refused. OpenFOAM 14 cases run with OpenFOAM 13's solver forms and say so in the log; OpenFOAM 14's rewritten XiFluid is refused. Gate `of14CaseSyntax`.
- ESI v2606 cases with anisotropic or multi-material solids get a notice that solid heat diffusion follows v2412.
- Utilities run on an OpenFOAM Foundation case (Foundation banner, `foamRun`/`foamMultiRun` or a `solver` entry in `controlDict`) now write OpenFOAM 13's file forms: headers without `version`/`arch`, `[]` for dimensionless fields, long lists on their own line, typed empty lists (`List<scalar> 0()`), `List<word>` patch groups, binary lists ending at `)`, and its `owner`/`neighbour` notes. blockMesh, setFields (with OpenFOAM 13's log) and the other mesh utilities match OpenFOAM 13 file for file on the tested tutorials.
- `vela decomposePar` and `vela reconstructPar` on Foundation cases follow OpenFOAM 13: its logs (class-by-class field lists in OpenFOAM's order), processor patches without `transform`, no `boundaryProcAddressing` (reconstructPar rebuilds it), `prghTotalPressure`/`totalPressure` written forms, `volScalarField::Internal` fields, the linked `uniform` directory, and the options `-cellProc`, `-copyZero`, `-copyUniform`, `-noFields`, `-force` (decomposePar) and `-rm`, `-noFields`, `-noLagrangian`, `-noSets`, `-cellProc` (reconstructPar). processorCyclic patches, `-fields` decomposition and Lagrangian clouds of Foundation cases are refused for now.
- OpenFOAM v2412 overset cases (`overPimpleDyMFoam`, `overSimpleFoam`): the v2412 inverseDistance rules (POROUS cells, hole acceptors skipped as donors), the v2412 overset patch coefficients, and v2412's interpolation of every field result at the acceptors. simpleRotor, the moving cylinder (laminar and kEpsilon), aeroFoil and twoSimpleRotors match OpenFOAM v2412 to round-off.
- `selectionMode cellType` (the POROUS cells, re-selected as the mesh moves) and the v2412 `velocityDampingConstraint` (coefficient `C`, v2412 log line), as used by the v2412 rotatingSquare tutorial.
- OpenFOAM v2412 `overInterDyMFoam` (simpleRotor): the v2412 acceptor passes in the alpha, momentum and pressure steps, the overset patch in the MULES limiter and in under-relaxation, zero flux through the overset patches, the per-iteration `oversetAdjustPhi`, and v2412's assignment of HbyA through U's boundary conditions. simpleRotor matches OpenFOAM v2412 to round-off for every alpha setting.
- OpenFOAM v2412 `overInterPhaseChangeDyMFoam` (Schnerr-Sauer), `staticOversetFvMesh` and the v2412 overset patch `fluxCorrection`. The v2412 overset tutorials of overLaplacianDyMFoam, overPotentialFoam, overRhoPimpleDyMFoam, overRhoSimpleFoam, overBuoyantPimpleDyMFoam and overInterDyMFoam (floatingBody, rigidBodyHull, twoSquaresOutDomain) match v2412 to round-off. New gate `oversetV2412` against stored v2412 results.
- OpenFOAM v2412 `overCompressibleInterDyMFoam` (compressibleTwoSimpleRotors), with v2412's acceptor passes in the energy equation's diffusivity, the density and pressure updates and the stresses. Added to the `oversetV2412` gate.
- `vela decomposePar` and `vela reconstructPar` take `-region` and
  `-allRegions` on OpenFOAM 13 cases (regions from `regionSolvers`, OpenFOAM
  13's region-prefixed log). Gated by `foundationParRegions`.
- Opt-in `VELA_PARALLEL_CELL_VALUE_CORRECTION=1` moves coupled clouds with
  `cellValueSourceCorrection on` in parallel, estimating the sources of the
  parcels before each one from the last step's cell sources and the parcel's
  rank in its cell. Off by default (the default stays identical to OpenFOAM);
  a notice marks the run as approximated. Results are repeatable and
  independent of the thread count.
- `vela PDRsetFields` runs on meshes with a PDRblockMesh outer region (outer cells take the default values, as OpenFOAM v2412 does), and v2412 cases get v2412's output forms: `patchNames` (ground, outer), `U` and `nut` in place of `Ubet` and `mut`, `wallPatch`/`cyclicMasterPatch` in PDRMeshDict and `minThresholdValue` on blow-off walls.
- `polyHexcoreMesh`: `domain { background true; }` meshes inside the mesh in `constant/polyMesh` (blockMesh's, of any shape) instead of a box. The patches keep their names and types, and cyclic patches are refused.
- `polyHexcoreMesh`: `layerControls { convexFeatureAngle <deg>; }` lets prism layers fan round outward (convex) edges up to their own angle, while `featureAngle` keeps stopping them at inward ones. On a wrapped motorBike `featureAngle 75; convexFeatureAngle 120;` raised layer coverage from 53% to 69% of the wall faces. The default stays at `featureAngle`, so existing meshes don't change.
- `polyHexcoreMesh` has an opt-in `refinement { edgeRefinement { levels 1; angle 30; } }`. It refines the cubes where a wall face came out cut across a sharp edge (two edges in one cube, such as a roof ledge narrower than the cells), then redoes the cut; with it off and no layers, a warning names it when many wall faces are cut across an edge. windAroundBuildings' building drag goes from 4.6% to 1.2% below snappyHexMesh's.
- `polyHexcoreMesh`: `domain { cellSize h; }` without `min`/`max` meshes inside the surfaces in their bounding box grown by 1.5 cells (foamyHexMesh's blob and flange cases).
- `polyHexcoreMesh`: sharp surface edges (`sharpEdgeAngle`, default 45 degrees) are kept in the cut: cube faces bend through the edge and walls split along it, on walls and zone surfaces (not yet with surface-grown layers). The mesher warns when patches come out more than 10% short of their surface's area.
- `polyHexcoreMesh`: thin-part check and refinement. After the cut the mesher warns about patches that lost more than 10% of their area where another part of the surface faces them across within a cube (a part or slot thinner than the cubes); `refinement { thinRefinement { levels 2; } }` refines those cubes and redoes the cut, so the part is meshed instead of vanishing (gap_detection's plates). Walls lost through a leak are not refined.
- `vela polyHexcoreMesh` reads legacy VTK surfaces (ASCII polydata, as snappyHexMesh does), with a CELL_DATA `region` field giving patch regions; a VTK file with lines only is refused with a message.
- `polyHexcoreMesh` zones: `cellZoneInside insidePoint`, open zone surfaces (with `insidePoint`), `faceType baffle` and `boundary` (snappyHexMesh's patch names), zones inside zones, and surface `patchInfo` types. The membrane, annularThermalMixer, relativeMotion, propeller, rotatingFanInRoom and mixerVesselAMI tutorials now mesh with their zones.
- `polyHexcoreMesh`: closed refinement surfaces with snappyHexMesh's `faceZone` / `cellZone` / `cellZoneInside` keys become cell and face zones (for MRF, porous zones) instead of walls. The mesh conforms to the surface, and the zones are written to `constant/polyMesh/cellZones` and `faceZones`. Open zone surfaces and `faceType` other than `internal` are refused.
- `vela reconstructParMesh` follows OpenFOAM v2412's default merge on v2412 cases (matched processor patches, all meshes added at once, v2412 point numbering, log and addressing layout); gate `reconstructParMesh2412`. gap_detection, turbineSiting, blob, flange and mixerVessel are bit-identical.
- `vela reconstructPar` reconstructs OpenFOAM 13 processor meshes with non-conformal couples as OpenFOAM 13 does: moved points and `fvMesh/polyFaces` per time, couple patch values and surface fields (rotatingCube after three parallel foamRun steps identical).
- `vela reconstructPar` on OpenFOAM 13 cases rebuilds a missing or out-of-date complete mesh from the processor meshes (after parallel meshing), writing the mesh, `cellProc` and the processor addressing as OpenFOAM 13 does (gate `foundationParRebuild`).
- `vela reconstructPar` on OpenFOAM v2412 cases writes v2412's log (Create time and per-processor controlDict reports, `Reconstructing fields` / `region=`, FV and point sections class by class with sorted names, no lagrangian/FA fields) and its patch field forms (value where the processor fields had it, generic patch fields as primitiveEntry writes them, uniformFixedValue kept on faceless patches, table Function1s in v2412's list layout), moved points reconstructed, and the readUpdate warning when the case mesh moved but the processor meshes did not. Gate `reconstructPar2412` against stored v2412 output. `-allRegions` over the regionProperties regions. Lagrangian clouds reconstructed (coordinates, positions in the complete mesh, IOFields). Finite-area area fields reconstructed. Collated cases (`processors<N>/`) read as v2412 reads them. Coded patch fields and coded Function1s: v2412 dynamicCode log lines and written forms (library must already be compiled). Processor sets, refinement data and finite-area edge fields are refused for now.
- Lagrangian clouds read OpenFOAM v2412's `multiInteraction` patch
  interaction model with `standardWallInteraction` and
  `recycleInteraction` sub-models (the recycleParticles tutorial's
  setup): parcels leaving through a recycle outlet come back at a random
  point of its inlet patch with `nParticle` scaled by `recycleFraction`,
  with v2412's log report and restart counters. Validated against v2412
  by the `recycleInteractionV2412` gate.
- `vela refineHexMesh` maps and rewrites the volume fields of the start time in v2412 cases (pipeLattice identical with v2412); `coded*` patch types are refused.
- `vela refineHexMesh` writes OpenFOAM v2412's forms for v2412 cases (log header and `pointBoundaryMesh` debug list, labelIOList layout of `cellLevel`/`pointLevel`, `level0Edge` spacing, binary `refinementHistory` and `level0Edge`) and now keeps cell zones in every dialect; gate `refineHexMesh2412`.
- `vela refineMesh` reads OpenFOAM 13 cases: `set`, `zone` and `zones`
  selections (zone generators refined in sequence), per-zone `coordinates`
  with `e1`/`e2`/`e3` or `fieldBased`, overwrite by default with
  `-noOverwrite`, and OpenFOAM 13's log, geometry and zone mapping. Gated
  by `refineMesh13`; the OpenFOAM 13 throttle, wave, wave3D,
  floatingObjectWaves and DTCHull refinements match exactly.
- `vela refineMesh` on OpenFOAM v2412 cases writes `cellMap` and the
  `refinedCells` set in v2412's list layout. Gate `refineMesh2412`; all 3
  v2412 tutorial calls are identical.
- `vela renumberMesh` on OpenFOAM 13 cases carries snappyHexMesh's `cellLevel`, `pointLevel` and `level0Edge` as OpenFOAM 13 writes them, so the DTCHull and planingHull mesh scripts run through (gate `renumberMesh13`).
- `vela renumberMesh` on OpenFOAM 13 cases: overwrite by default with `-noOverwrite`, `-noFields`, OpenFOAM 13's time selection, log and mesh file forms (gate `renumberMesh13`).
- `vela renumberMesh` on OpenFOAM v2412 cases: v2412's Cuthill-McKee order
  (neighbours queued by ascending degree), its log with the field list and
  timings, `-no-fields`, `-renumber-method CuthillMcKee`, the v2412 written
  forms of the patch types it constructs and of the hexRef8 files; field
  files carry the plain time as location. Gate `renumberMesh2412`.
- `vela setAlphaField -dict <file>` reads another dictionary, as OpenFOAM's (the StefanProblem tutorial's `setAlphaFieldDict.liquid` and `.gas`).
- `vela setAlphaField` on OpenFOAM v2412 cases: v2412's implicit functions
  (plane, sphere, cylinder, sin, ellipsoid, paraboloid, composedFunction)
  and cutCellIso arithmetic, so the field matches v2412 to the last bit,
  with `invert` and v2412's log. Gate `setAlphaField2412`; all 8 tutorial
  calls are identical.
- `vela setAtmBoundaryLayer` (OpenFOAM 13's setAtmBoundaryLayer): U, k and epsilon set to an atmospheric boundary layer and written in OpenFOAM 13's form, matching OpenFOAM 13 (stackPlume); gate `setAtmBoundaryLayer13`. Include paths now expand nested and unclosed `${...}` as OpenFOAM does.
- `vela setFields` on OpenFOAM 13 cases applies `extrapolatePatches` (it was ignored) and, on meshes with non-conformal couples, prints OpenFOAM 13's stitcher log and keeps the couples' patch fields (rotatingCube and mixerVesselHorizontal2D setFields identical).
- `vela setFields` on OpenFOAM v2412 cases prints v2412's warning for face sources that catch internal faces and writes `totalPressure` with v2412's defaults; new gate `setFields2412` checks the log and fields against stored v2412 output.
- `vela setFields` on OpenFOAM v2412 cases: `-region`, v2412's log, coupled patch values (cyclicAMI, overset) and the AMI creation log, `fixedFluxPressure` gradient and generic patch entries as v2412 writes them; all v2412 tutorial setFields calls that run match.
- `vela setWaves` is OpenFOAM 13's setWaves: volume fraction and velocity fields from Airy, Stokes2, Stokes5 and solitary waves (constant/waveProperties), cut on OpenFOAM 13's cell tets, written in OpenFOAM 13's field form; identical to OpenFOAM 13 on synthetic cases and the wave, wave3D, floatingObjectWaves and waveSubSurface tutorials (gate `setWaves`). The OpenFOAM 13 wave models live in `vela/fv/foundation_waves.hpp` for the wave boundary conditions to reuse.
- `skewCorrected <scheme>` convection and `interpolationSchemes { default skewCorrected linear; }` in the incompressible solvers follow OpenFOAM's skewness correction (was taken as the inner scheme); contaminatedDroplet2D matches OpenFOAM, gate interfaceSurfactant gains a dropletSkew case.
- `vela snappyHexMeshConfig` is OpenFOAM 13's snappyHexMeshConfig: it classifies the surfaces in constant/geometry (external boundary, walls, inlet/outlet regions, cell and rotating zones, baffles) and writes blockMeshDict (Cartesian or cylindrical background), snappyHexMeshDict, meshQualityDict and surfaceFeaturesDict with the same text and log as OpenFOAM 13; identical on synthetic cases and the stackPlume and aeratedStirredTankMRF tutorials (gate `snappyHexMeshConfig`).
- `vela snappyHexMesh` meshes OpenFOAM 13 cases as OpenFOAM 13 does, castellation and snapping and layer addition (overwrite by default, `constant/geometry` surfaces, `triSurface`/`collection` types, `insidePoints`, `level`, `distance`, `insideSpan` and `outsideSpan` regions, per-triangle surface levels, OpenFOAM 13 cell removal and baffle steps, OpenFOAM 13 snap driver with implicit and explicit feature snapping, OpenFOAM 13 layer driver and medial-axis mover, OpenFOAM 13 particle tracking for feature-edge refinement, OpenFOAM 13 triangle bounding-box rejection in surface intersections, named surfaces with cellZones and faceZones (`mode` inside/outside/insidePoint, zone baffles around the snap, faceZones of type baffle and boundary, the open-surface warning, OpenFOAM 13's split-face bookkeeping in shell refinement steps, existing patches reused for surface regions), built-in `caseDicts/mesh/generation` defaults, symmetry patches keeping their displacement between morph iterations, OBJ coordinates read straight to double, OpenFOAM 13 free-standing baffle test, OpenFOAM 13 layer sets, fields and table order, layers-only runs on refined meshes with faces in several faceZones and per-patch `mergeFaces`, OpenFOAM 13 duplicate-face test, every face checked at each layer-mover scaling, background cells that are not hexahedra kept unrefined, `tetBasePtIs` written as OpenFOAM 13 does); flange, pipe, cyclone, heatedDuct, annularThermalMixer, iglooWithFridges (with layers), propeller, motorBike, motorBikeSteady, rotorDisk, turbineSiting, windAroundBuildings, wingMotion, cavitatingBullet, mixerVessel, sloshingCylinder, membrane, stackPlume, aeratedStirredTankMRF, shellAndTubeHeatExchanger drivaerFastback (small and default meshes), DTCHull, DTCHullMoving, DTCHullWave and planingHullW3 identical, new gate `snappyHexMesh13`.
- `vela snappyRefineMesh` refines the cells cut by a surface until the edges are short enough (hexRef8 for hexahedra, the cell looper for the cells next to refined ones), writing the cellSets of each round and the `refinementLevel`, matching OpenFOAM v1912's snappyRefineMesh.
- `compressibleInterDyMFoam` adds and removes cell layers (`dynamicMotionSolverTopoFvMesh`), so the sphereDrop tutorial runs, its `sixDoFRigidBodyDisplacement` sphere moving smoothly across each layer change.
- `vela mergeOrSplitBaffles -split` duplicates the points shared by the two sides of baffles and writes the `duplicatedPoints` pointSet, matching OpenFOAM v1912.
- `vela splitBaffles` is OpenFOAM 13's splitBaffles: the same point duplication over the points of non-coupled patches, with cyclic pairs joining their cells and snappyHexMesh's `pointLevel` extended to the new points.
- `vela splitMeshRegions` on OpenFOAM v2412 cases: v2412's full log,
  interface `mappedWall` patches with only the `wall` group, label lists and
  dummy region files in v2412's layout. Cyclic faces between two regions
  are refused in every dialect. Gate `splitMeshRegions2412`; all 13
  tutorial calls the sweep reaches are identical.
- `vela star3ToFoam` (OpenFOAM 13's star3ToFoam): pro-STAR v3 meshes with hex, prism, pyramid and tet cells, matching OpenFOAM 13 (nacaAirfoil); gate `star3ToFoam13`. OpenFOAM 13 cases also get OpenFOAM 13's `inGroups` form from the shape-mesh converters.
- Steady SIMPLE runs (simpleFoam, rhoSimpleFoam, buoyantSimpleFoam,
  buoyantBoussinesqSimpleFoam) that reach their end time without meeting
  `residualControl` end with an advisory notice: the fields still above
  their targets, their last initial residuals, which are no longer falling,
  and what to try (run longer, or solve those fields more tightly). It is
  printed once, only when the case sets residualControl, and never counts
  as an error under `-strict`.
- `vela stitchMesh` on OpenFOAM v2412 cases: v2412's zone names
  (`Side0Zone`/`Side1Zone`) and its layout of `meshPhi`, `meshModifiers` and
  `uniform/time`. Gate `stitchMesh2412`; the v2412 tutorial is identical.
- Validation gate for the porousSimpleFoam straightDuctImplicit tutorial: its whole Allrun (foamyHexMesh, both collapseEdges steps, porousSimpleFoam) against OpenFOAM v1912, with VelaCFD's foamyHexMesh making the mesh for both codes.
- `vela subsetMesh -noFields` on OpenFOAM 13 cases: `system/subsetMeshDict` with a zone generator, `-cellZone`, `-cellSet`, overwrite by default and OpenFOAM 13's log and `internal` exposed-face patch (gate `subsetMesh13`).
- `vela subsetMesh` on OpenFOAM v2412 cases: the subset mesh's
  `polyMesh/pointMesh/boundary`, sets in v2412 form, v2412's log lines and
  mapping warnings, a new patch for a missing `-patch`, the patch types
  v2412 constructs in their own form, and `uniformFixedValue` point patches
  evaluated on points new to the patch. Entries v2412 leaves uninitialised
  on exposed faces are refused. Gate `subsetMesh2412`; all 24 tutorial
  calls the sweep reaches are identical.
- `vela surfaceFeatureExtract` supports `geometricTestOnly`, `insideBox`/`outsideBox` subsets (with OpenFOAM's `subsetBox.obj`/`deleteBox.obj`), and skips OBJ records other than `v`/`g`/`f` (such as `vn`) as OpenFOAM does; the OBJ reader shared by other tools no longer refuses them.
- `vela surfaceFeatureExtract` writes v2412's point curvature (`curvature yes`) and its VTK surface (`writeVTK yes`); airfoilWithLayers and block_with_curvature are identical with v2412 (gate `surfaceFeatureExtract2412`).
- `vela surfaceFeatures` is OpenFOAM 13's surfaceFeatures (`system/surfaceFeaturesDict`, surfaces in `constant/geometry`), matching its files and log on all supported OpenFOAM 13 tutorials.
- `vela surfaceMeshExtract -featureAngle` (OpenFOAM v2412): feature-edge and
  feature-point point patches written to `polyMesh/pointMesh/boundary`, and
  `-extractZonePoints`. Gate `surfaceMeshExtract2412`; 6 of the 7 v2412
  tutorial calls are identical (the VTP one is refused).
- `vela surfaceTransformPoints` follows OpenFOAM v2412 on v2412 cases: `-recentre`, `-centre`/`-auto-centre`, `-rotate-x/-y/-z`, `-read-scale`/`-write-scale`, `-cylToCart`, v2412 STL point merging and OBJ number reading (gate `surfaceTransformPoints2412`).
- `vela topoSet` supports haloToCell, shapeToCell (hex), targetVolumeToCell, regionToFace, sphereToFace/Point, cylinderToFace/Point and, in OpenFOAM v2412 cases, faceZoneToCell, cellToFaceZone and cellToFace `option outside`; a source of another kind adds its labels as OpenFOAM does.
- `vela topoSet` supports v2412's `planeToFaceZone` (all faces on the plane or the closest contiguous region, oriented by the side above the plane) and `setAndNormalToFaceZone`; the squareBend tutorials and sphereDrop give the same zones as v2412 (gate `topoSet2412`).
- `vela topoSet -region <name>` (mesh, sets and fields of the region; `-dict <dir>/<file>` read from `<dir>/<name>/<file>` as OpenFOAM does), the boundaryToFace and v2412 boundaryToCell sources, and named action dictionaries (v2412); set files now have OpenFOAM's exact layout.
- `vela topoSet` prints OpenFOAM v2412's wording for every source message in v2412 cases (set and zone lists, "Using zone", cylinder messages, regionToCell's region report, "Removing zone"), and supports `patchToCell`.
- `vela transformPoints` on OpenFOAM 13 cases takes OpenFOAM 13's transformation string (translate, scale, Rx/Ry/Rz, Ra) with `-pointZone`/`-pointSet`, and writes OpenFOAM 13's log and points (gate `transformPoints13`).
- `vela transformPoints` follows OpenFOAM v2412 on v2412 cases: `-recentre`, `-centre`/`-auto-centre`, `-rotate-x/-y/-z`, `-cylToCart`, v2412 operation order and log, and rotated fields in v2412 forms (gate `transformPoints2412`).
- `docs/tutorial-compatibility.md` lists every OpenFOAM v1912 and v2412 tutorial with whether VelaCFD matches it, runs it or refuses it (tutorials whose support is still in review are listed as coming, not as matching), and the reason in plain words, generated from `docs/data/tutorials-*.csv` by `ci/docs/tutorial_compatibility.py` (CI checks it is current). OpenFOAM 13 has a placeholder until its recount is done.
- The `age` and `comfort` function objects also run OpenFOAM v2412 cases (heatTransfer/buoyantSimpleFoam/comfortHotRoom): inletOutlet age patches, v2412's `muEff = rho*nut + mu` diffusion, the cloth temperature clamped to 10-40 degC at each iteration, and the operative temperature `Top`.
- Multi-region heat transfer couples regions meshed on their own: mapped walls with `sampleMode nearestPatchFaceAMI` take the neighbour's temperature and conductance as face-area-weighted AMI sums, as OpenFOAM v2412 (multiRegionHeater_autoPatch).
- Cases with an OpenFOAM v2412 banner use v2412's cyclicAMI weights (advancing-front walk with projected areas, box-centre seeds and the 0.95 per-vertex restart) and its near-wall distance over all wall patches together; rotatingFanInRoom matches v2412 to 4e-9. Gate `ami2412`.
- `nutUSpaldingWallFunction` with a `tolerance` other than 0.01 and `wallDist` method `exactDistance` (OpenFOAM v2412).
- interfaceTrackingFvMesh reads the OpenFOAM v2412 finite-area layout (`constant/finite-area`, `<time>/finite-area`); contactAngleCavity matches v2412.
- Spalart-Allmaras DES models in cases with a v2412 banner: the ft2 trip term follows v2412's `ft2` switch (off by default), and `turbulenceFields` writes `fd` and `LESRegion`; vortexShed matches v2412. Gate `des2412`.
- The OpenFOAM v2412 `Curle` function object (cases with a v2412 banner): acoustic pressure at observer points or at the faces of an OBJ/STL surface, written as observer tables or a collated EnSight series; the vortexShed tutorial's outputs match v2412.
- AMIWeights `writeFields true` in v2412 cases: the weight-sum VTK files of both sides of each cyclicAMI pair, identical to v2412's (gate `ami2412`).
- `AMIWeights` `writeFields yes`: each AMI pair's weight sums as `postProcessing/<name>/<time>/<patch>_src.vtp` and `<neighbour>_tgt.vtp` (serial runs).
- OpenFOAM v2412 cloud-film coupling on finite-area films: `kinematicSurfaceFilm` (`absorb`, `bounce`) on a `velocityFilmShell` wall with kinematicParcelFoam, the film's `filmSeparation` (`OwenRyley`) injection model and the `limitHeight` finite-area option, validated against stored v2412 results (gate `filmCloudV2412`).
- v2412 `coneInjection` injector order (shuffled with the cloud's random numbers before each parcel).
- reactingParcelFoam with a `thermoSurfaceFilm` cloud on a v2412 `velocityFilmShell` film (liquidFilmStepWithSprinklers), `const`/`hConst` thermo with `reactingMixture`, and the v2412 `setTimeStepFaRegion` function object (film Courant number limit); gate `filmCloudV2412` gains a reactingParcelFoam case.
- `splashBai` on v2412 finite-area films and finite-area meshes over several `velocityFilmShell` patches (splashPanelFilm); gate `filmCloudV2412` gains a splash case on a two-patch film.
- OpenFOAM v2412 atmospheric models: the `atmCoriolisUSource`, `atmAmbientTurbSource`, `atmBuoyancyTurbSource`, `atmLengthScaleTurbSource` and `atmPlantCanopy{U,T,Turb}Source` options, the `atmEpsilonWallFunction`, `atmOmegaWallFunction` and `atmAlphatkWallFunction` wall functions, the `atmTurbulentHeatFluxTemperature` condition, the `kL` turbulence model, the `ObukhovLength` function object, `freestream` with `freestreamBC`, and the `directionalMeshWave` wall distance. The atmForestStability and atmFlatTerrain tutorials now match v2412.
- OpenFOAM v2412 atmospheric cases run: `atmBoundaryLayerInletVelocity`, `K`, `Epsilon` and the new `atmBoundaryLayerInletOmega` in their v2412 form (ground from the patch's lowest point plus `d`, `C1`/`C2`, `initABL`), `atmNutkWallFunction`, and `actuationDiskSource` with the v2412 `Froude` and `variableScaling` variants, monitor cells and its `actuationDiskSource.dat` table. The v2412 turbineSiting and atmDownstreamDevelopment tutorials now match v2412.
- OpenFOAM v2412's coded motion solver (`motionSolver coded`): the case's `curPoints()` code gives the mesh points, with `boundBox` and `tmp<T>::New` in the coded interface. Runs now start from controlDict's `startTime` when the case has no time directory, as OpenFOAM's do (v2412 twistingColumn matches v2412 to the last bit).
- The v2412 `ReynoldsNumber` and `WeberNumber` cloud functions also run on colliding clouds with `pairCollision` (the `icoUncoupledKinematicParcelFoam` hopper tutorials).
- Gate `v2412ComfortHotRoom` and notes in docs/numerics.md: with the multicolour DILU, v2412's comfortHotRoom tutorial settles in another steady state from OpenFOAM's; `preconditioner sequentialDILU;` for k and epsilon reaches v2412's.
- interCondensatingEvaporatingFoam cases with a v2412 controlDict banner use OpenFOAM v2412's forms: the phase change from the current temperature, the implicit latent-heat source of the mixture, `rhoCpPhi = rhoPhi (Cp1 - Cp2) + phi rho2 Cp2`, no rho equation, the interface curvature corrected after the phase fraction, and `mDotC`/`mDotE` written. The condensatingVessel tutorial matches v2412 to round-off (new gate `v2412Condensating`).
- `vela createPatch` takes `-allRegions` and OpenFOAM v2412's `constructFrom autoPatch`, which finds the walls between separately meshed regions and creates their AMI-mapped patch pairs.
- Cases with an OpenFOAM v2412 banner: the LES deltas `DeltaOmegaTilde` and `SLADelta`, `useSigma` (with `Cd1Sigma`) for the Spalart-Allmaras and k-omega SST DES/DDES models, SpalartAllmarasIDDES `fe false`, `turbulenceFields`/`DESModelRegions` `LESRegion` of kOmegaSSTDES/DDES and yPlus `writeFields` (the wallMountedHump setups). Gate `les2412`.
- Solver runs follow OpenFOAM v2412's formulas where v2412 differs from v1912 when the case's `system/controlDict` banner names v2412 or later. The log then says `OpenFOAM v2412 forms (controlDict header)`. Other cases keep v1912's behaviour, and `VELA_OPENFOAM_DIALECT=v1912|v2412` overrides the detection.
- In v2412 mode, `nutUBlendedWallFunction` bounds its log-law term as v2412 does (`log(max(E y+, 1 + 1e-4))`). simpleFoam/backwardFacingStep2D now matches v2412.
- dsmcFoam cases whose controlDict banner names OpenFOAM v2412 draw the random points of dsmcInitialise and of the FreeStream inflow in v2412's order, and track molecules with v2412's particle tracking. freeSpaceStream (v2412) now matches OpenFOAM v2412 exactly (was 0.4 off).
- `fieldAverage` windows in cases with an OpenFOAM v2412 banner: `windowType approximate` and `exact` (time and iteration bases), `windowName` and `useNamePrefix` (gate fieldAverage2412).
- OpenFOAM v2412 surface film forms: the contact angle `normal` distribution with v2412's keys (`mu`, `sigma`) and sampling, `RosinRammler` with `lambda` in the film's `drippingInjection`, the `filmFlux` function object, and `surfaceFieldValue` in the film region. v2412's rivuletPanel tutorial now runs and matches v2412.
- v2412 finite-area cases: surfactantFoam, sphereSurfactantFoam and liquidFilmFoam read `system/finite-area/faSchemes|faSolution` and `<time>/finite-area/` fields and write area fields there, and with the v2412 banner the area mesh uses v2412's point area normals and always-on skew correction. The planeTransport and sphereTransport v2412 tutorials match to round-off (gate `v2412FiniteArea`).
- The v2412 `surfaceCourantNumber` function object in surfactantFoam, sphereSurfactantFoam and liquidFilmFoam (its .dat file and result field), and `faSolution` `cache` entries are read; the v2412 liquidFilmFoam cylinder tutorial matches.
- OpenFOAM v2412's `electricPotential` function object (phase-weighted conductivity, derived current and charge density) and the `electrostaticDeposition` wall condition (electrostatic painting): the electrostaticDeposition tutorial's electric fields match v2412 to 1e-10 and the coating thickness exactly; gate `electricPotentialV2412`.
- OpenFOAM v2412's `graphFunctionObject`: SVG graphs of solverInfo, forceCoeffs and field-value results, byte-identical to v2412's; solverInfo now publishes its `_initial`, `_final` and `_iters` results. Gate `graphV2412`.
- `runTimePostProcessing` entries no longer stop a run: VelaCFD does not render these images and says so in the log (ParaView can make them from the written results). It is listed as not supported.
- The `CoBlended` convection scheme, and `blendingFactor` of it.
- Function objects in their v2412 forms in v2412 cases: field names without the object prefix (`useNamePrefix`), `norm`, `LambVector`, the `histogram` models, momentum `writeMomentum`, valueAverage `windowType`, and yPlus of `nutkWallFunction` patches (gate `v2412FunctionObjects`, the pisoFoam RAS cavity tutorial).
- Function objects find a field's old time as `<field>_0` (add of `k` and `k_0`); `zeroGradient` takes field patterns; volFieldValue writes `writeFields` (the region's cell values as `<field>_<region>`).
- The v2412 laminar model `generalizedNewtonian` with the `powerLaw` viscosity model runs in the incompressible and compressible solvers and writes `generalizedNewtonian:nu`, as v2412 does (squareBendLiqNoNewtonian, gate `v2412GeneralizedNewtonian`).
- `iterativeGauss`, `faceLimited` and `faceMDLimited` gradient schemes (OpenFOAM v2412), validated against v2412 on all 26 setups of the skewnessCavity tutorial (gate v2412GradSchemes).
- OpenFOAM v2412 implicit region coupling: `useImplicit true` on `compressible::turbulentTemperatureRadCoupledMixed` walls (or `coupledEnergyField true`) solves the energies of all regions of chtMultiRegionFoam and chtMultiRegionSimpleFoam as one matrix, as v2412's `fvMatrixAssembly`. Matches v2412 on the 2DImplicitCyclic, cpuCabinet and snappyMultiRegionHeaterImplicit tutorials. Gate `v2412ImplicitCyclic`.
- Fluid regions of multi-region cases accept plain `cyclic` patches (2DImplicitCyclic).
- OpenFOAM v2412 interFoam, interIsoFoam and overInterDyMFoam cases with `density variable` in turbulenceProperties: the turbulence model is solved density-weighted (mixture density, convected by `rhoPhi`) as v2412 does, and like v2412 the first step uses `nut` as read. The v2412 damBreak RAS tutorial now runs and matches v2412.
- OpenFOAM v2412 cloud functions `patchInteractionFields`, `particleHistogram` (patches) and `particleZoneInfo` (vtk writer), as v2412 writes them.
- interIsoFoam runs OpenFOAM v2412's porosity (`constant/porosityProperties` with `porosityEnabled true`, the JensenEtAl2014 Darcy-Forchheimer and added-mass terms, the `porosity` field in the isoAdvection, mass flux, phase fraction and Courant numbers). It was ignored before, which put the porousDamBreak tutorial's pressure off by 7e-3; it now matches v2412 to 1e-10. compressibleInterIsoFoam refuses `porosityEnabled` in `constant/porosityProperties` (v2412 stops too) instead of looking for it in the alpha dictionary.
- The surfaces function object samples `isoSurfaceCell` surfaces (the cell algorithm, cut at every write; cell values), as the v2412 porousDamBreak tutorial writes its free surface. Two-phase transportProperties may keep the coefficients of viscosity models a phase does not select (`CrossPowerLawCoeffs`, `BirdCarreauCoeffs`): they are ignored as OpenFOAM ignores them, also under `-strict`.
- `momentumError` with `cellZones` and `nLayers` (OpenFOAM v2412 zoneSubSet): computed on the zones' sub-mesh and written as `momentErrorMap`; rhoSimpleFoam/aerofoilNACA0012 matches v2412 to 2e-13. `readFields` accepts v2412's `readOnStart`.
- `momentumError` function object (OpenFOAM v2412): the residual of the steady momentum equation, div(phi,U) + grad(p) + divDevRhoReff, as the airFoil2D tutorial; `turbulenceFields` estimates k and epsilon of Spalart-Allmaras as v2412, and `mag`/`magSqr` take its `R` tensor. Matches v2412 to 1e-13 (gate `v2412MomentumError`); `cellZones` is refused.
- `exprField` function object (OpenFOAM v2412): fields from expressions of the run's fields, `action modify` with a `fieldMask` (`pos()`, `cellZone(...)`), as compressible/rhoSimpleFoam/squareBend.
- Cases whose controlDict banner names OpenFOAM v2412 run MPPIC as v2412 does: the averages and the damping and packing fields are built at the start of the step, before the injection, and each parcel adds the velocity correction inside every tracking step. The `normal` size distribution follows v2412 (`mu` and `sigma` through the normal CDF), and patch injection draws its random point in v2412's order. MPPICFoam column (v2412) goes from 0.19 to round-off and injectionChannel from 2e-3 to a match (3e-11).
- multiphaseEulerFoam cases with a v2412 controlDict banner order their phase pairs by v2412's pair hash. The order decides which drag coefficient the pressure equation pairs with which phase pair, so the damBreak4phase tutorials moved by up to the size of the velocity (v1912's order); they now agree with v2412 to about 1e-8. `maxAlphaCo`, which the solver never reads, no longer stops `-strict` runs.
- v2412 `norm none` in fvSolution solver entries: residuals are not normalised (factor 1), as v2412's lduMatrix NO_NORM. The pitzDaily-stepFunction scalarTransportFoam tutorial now matches v2412.
- OpenFOAM v2412 `oscillatingLinearMotion` for cases with a v2412 banner: `omega` and `amplitude` as Function1s of time and the optional `phaseShift` and `verticalShift` (the v2412 interFoam sloshingCylinder tutorial now matches v2412). New gate `v2412Motion`.
- outletMappedUniformInlet reads OpenFOAM v2412's `outlets` form: several outlet patches, each with an optional offset, fraction and timeDelay, plus a uniformValue, evaluated once per time step as v2412 does (lagrangian/reactingParcelFoam/airRecirculationRoom).
- The v2412 `particleDose` cloud function: each parcel's dose `D` adds the named field (`GName`, default `G`) in its cell times the time step after every evolve, and is written with the cloud. The v2412 `adjustable` spelling of `adjustableRunTime` is accepted for function-object controls (coalChemistryFoam/simplifiedSiwek uses both).
- Cases whose controlDict banner names OpenFOAM v2412 track particles as v2412 does: a new particle is located from its cell's centre starting in the tet a trial track goes furthest in, tet faces are hit only below `-detA*SMALL` (no 1.01 displacement factor in inverted tets), and a particle that tracks backwards through 10 tets stops. Parcels placed exactly on faces now land in the same cells as in v2412; the DPMFoam Goldschmidt tutorial (v2412) goes from 0.27 to a match (6e-11).
- OpenFOAM v2412 patch expression `PatchFunction1`s (`uniformValue { type expression; }` of `uniformFixedValue`), with `variables` and the patch functions `internalField()`, `snGrad()`, `deltaT()` and `arg()`, so v2412's squareBendLiq tutorial runs `-strict` and matches v2412. A `functions<scalar>` entry that the expression calls is refused by name.
- OpenFOAM v2412 patch functions: the `expression` PatchFunction1 as the `uniformValue` of `uniformFixedValue` (fields on the patch, `pos()`, variables averaged on other patches), and the `uniformMixed` condition (Function1 or expression value, gradient and value fraction). The v2412 TJunctionAverage tutorial matches v2412.
- The v2412 `meshedSurface` sampled surface (v1912's `triSurfaceMesh`).
- OpenFOAM v2412 `patchInjection` `velocityType` (`fixedValue`, `patchValue`, `zeroGradient`); in v2412 cases the random injection point is drawn in v2412's order.
- OpenFOAM v2412 interFoam phase-permeable walls: `prghPermeableAlphaTotalPressure` (p_rgh) and `permeableAlphaPressureInletOutletVelocity` (U), as in the damBreakPermeable tutorial.
- OpenFOAM v2412's `displacementPointSmoothing` motion solver: the laplacian and geometricElementTransform point smoothers, relaxation against the snappyHexMesh mesh-quality checks, the extra `meshPoint` point patches of `constant/polyMesh/pointMesh/boundary`, and the `surfaceSlipDisplacement` (nearest, OBJ) and `edgeSlipDisplacement` (edgeMesh) conditions with it. The v2412 badMove, faceZoneBlock, pipe and bendJunction tutorials match v2412 to the last bit (pipe without its coded function object).
- icoReactingMultiphaseInterFoam runs the walls of OpenFOAM v2412's
  poolEvaporation tutorial: `externalWallHeatFluxTemperature` with
  `kappaMethod fluidThermo` (the mixture's kappa + Cp mut/Prt), and the
  `wallHeatFlux` and `multiphaseInterHtcModel` function objects
  (`fixedReferenceTemperature` and `localReferenceTemperature`) report on
  them. New gate `v2412PoolEvaporation`.
- OpenFOAM v2412 dialect: coordinate systems with the compact `rotation axisAngle;` form (the porosity frame of the angledDuct tutorials), fluxSummary `mode cellZoneAndDirection`, a surface's own `surfaceFormat` and `formatOptions` with the writers' `scale` and `transform`, the cuttingPlane `transform`, and v2412's ensight surface writer defaults (binary, `fieldsDict` state file). The rhoPorousSimpleFoam angledDuct/implicit tutorial now matches v2412. Gate `v2412PorousAxisAngle`.
- The `coded` function object shim knows `regIOobject::store`.
- OpenFOAM v2412 probe files: for v2412 cases `probes` (and `thermoCoupleProbes`) write v2412's layout, one left-aligned `# Time` header line and left-aligned columns of width writePrecision + 7, and read `includeOutOfBounds` (false leaves out probes outside the mesh); gate `probesV2412` compares the files byte for byte with v2412's.
- reactingTwoPhaseEulerFoam and reactingMultiphaseEulerFoam cases whose controlDict banner names OpenFOAM v2412 follow v2412's forms: phase fractions clamped to [SMALL, 1 - SMALL], the internal-energy pressure work with `- contErr/rho`, and a kinetic energy K kept between steps (reset in the cells and on the boundary at each corrector, with the previous step's K as its old level). The laminar bubbleColumn (v2412) goes from 2e-2 to 1e-9 in the cells where both phases are present; where a phase is absent its temperature and velocity are left to round-off.
- OpenFOAM v2412 `dynamicRefineFvMesh` with a `solvers` dictionary of motion solvers (cases with a v2412 controlDict banner): the mesh is refined at its current points and then moved, with the motion's initial points carried through every refinement as v2412 maps them, and written as `points0` with the mesh. The v2412 interFoam oscillatingBox tutorial now matches OpenFOAM v2412. Serial runs from time 0; decomposed runs and restarts are refused.
- regionSizeDistribution in cases whose controlDict banner names OpenFOAM v2412 writes v2412's files: one per field (`diameter_<f>_sum_<f>_avg_<f>_dev`) plus `diameter_count`, as raw (`.xy`) or gnuplot (`.gplt`, which v1912 lacks and Vela refused), fields in sorted order and bins written even with no droplets, and uses v2412's maximum droplet volume pi d^3/6 (v1912: d^3/6), which decides which regions are background. Byte-identical to v2412 (gate v2412RegionSize).
- v2412 cases that run `rhoCentralFoam` on a moving mesh (v2412 merged `rhoCentralDyMFoam` into it, as in the movingCone tutorial) run as `rhoCentralDyMFoam`.
- v2412 cases: SpalartAllmarasDES/DDES/IDDES leave psi 0 with `lowReCorrection false` (v1912: 1), and the `vanDriest` delta uses v2412's nearest-wall y* with the per-cell y+ cut-off.
- OpenFOAM v2412 `scalarTransport` with a `phase` in interFoam for cases with a v2412 banner: s is convected with interFoam's last unlimited alpha flux (`alphaPhiUn`, zero in v1912), written by the function object after it executes (it was written before, with the solver's fields) and the corrector loop stops below `tolerance`. The v2412 interFoam waterChannel tutorial's s now matches. New gate `v2412ScalarTransport`.
- OpenFOAM v2412 `semiImplicitSource` forms: an explicit source given as `type exprField` (with `variables` and `functions<scalar>` called as `fn:name(...)`), and explicit or implicit sources given as a Function1 of time. Expressions also accept `fn:` calls. The fvOptions of a `scalarTransport` function object now run in compressible solvers too (the v2412 rhoPimpleFoam mixerVessel2D tutorial).
- solidFoam on a moving mesh (OpenFOAM v2412 movingCone): one motion solver or a solid-body motion, the energy's old level on the old volumes, PIMPLE `meshFluxCorrection`, and the points, motion fields and meshPhi written. The movingCone tutorial matches v2412 to 8e-13; new gate `v2412SolidMovingCone`.
- OpenFOAM v2412 `distributedDIC`/`distributedDILU` preconditioners (run as DIC/DILU), the `parProfiling` solver wrapper (runs its `baseSolver`) and function object, and the v2412 names in coded code (`IOobject::REGISTER`, `mesh.thisDb()`, `fvPatchFieldBase::zeroGradientType()`, `sleep()`). The v2412 IO/cavity_parProfiling tutorial matches v2412.
- Cases whose controlDict banner names OpenFOAM v2412 can use v2412's sorption conditions in rhoReactingFoam: `speciesSorption` (Langmuir equilibrium, PseudoFirstOrder kinetics) on a mass fraction, `enthalpySorption` (calculated from an enthalpy table, or estimated from Hvap) on the temperature, and the `patchCellsSource` fvOptions that apply their sources to the face cells. The adsorbed mass is written as `absorbedMass<specie>`. The combustion/rhoReactingFoam/groundAbsorption tutorial matches v2412, and a new gate, v2412Sorption, compares a sorbing box with stored v2412 output.
- OpenFOAM v2412 `multiDisplacement` motion solver (displacementLaplacian then displacementPointSmoothing), the v2412 displacementLaplacian with feature-edge point conditions (surfaceSlip, edgeSlip) and the `pointAttraction` point condition. The v2412 tutorial mesh/blockMesh/sphere7 now moves as v2412 does (serial runs; within 1e-15).
- Decomposed runs of the v2412 displacementPointSmoothing (laplacian smoother), the v2412 displacementLaplacian with feature-edge point conditions and multiDisplacement: the v2412 tutorial mesh/blockMesh/sphere7 now runs decomposed, as its Allrun does, within 1e-15 of v2412. `vela decomposePar` splits constant/polyMesh/pointMesh/boundary (v2412 meshPoint patches) per processor, with the matching point-field entries.
- OpenFOAM v2412 cloud functions of thermo, reacting and spray clouds: `ReynoldsNumber`, `WeberNumber`, `NusseltNumber` and `HeatTransferCoeff` (the sprayFoam aachenBomb tutorial's), and v2412's `RosinRammler` size distribution with `lambda`.
- OpenFOAM v2412 thin thermal shells: the `compressible::thermalShell` wall condition with its finite-area shell model and the faOptions `externalHeatFluxSource` and `contactHeatFluxSource`, as in v2412's hotRoomWithThermalShell tutorial. `vela makeFaMesh` reads v2412 `polyMeshPatches` entries as regular expressions.
- Cases whose controlDict banner names OpenFOAM v2412 follow two more v2412 forms: `hConst` and `eConst` without `Tref` take Tref = 298.15 K (and `Href`/`Eref` alone are accepted), and fvDOM on a 2-D mesh gives each ray v2412's solid angle (twice v1912's). sonicFoam RAS prism (v2412) goes from 2e-3 to a match and fireFoam smallPoolFire2D from 0.5 (G) to a match.
- Cases whose controlDict banner names OpenFOAM v2412 cut `cuttingPlane`, `isoSurface` and `distanceSurface` surfaces (in `surfaces`, and cuttingPlanes in surfaceFieldValue's `sampledSurface`; also `isoSurfaceTopo`) with v2412's default topological algorithm (`isoMethod topo`): marching tetrahedra with edge-end snapping and the per-cell polygon merge of `regularise` (diagcell by default, also cell, partial, full, clean and none), `offsets`, `isoValues` and `bounds`. isoSurface no longer needs `interpolate true` in these cases. Surfaces and their surfaceFieldValue integrals match v2412 to round-off (they were cut with v1912's point algorithm, a different set of faces). New gate v2412TopoCuttingPlane.
- twoPhaseEulerFoam cases with a v2412 controlDict banner give the second phase's internal-energy equation its own pressure work, `p ddt(alpha2)`, as v2412 does (v1912 used `p ddt(alpha1)` in both phases). bubbleColumnIATE and injection now agree with v2412 to round-off where both phases are present.
- OpenFOAM v2412's `vibrationShell` acoustic pressure condition with its `KirchhoffShell` plate on a finite-area mesh (`clampedPlate` edges, sub-cycling, `f0`/`f1`/`f2` damping), and the `externalFileSource` finite-area option reading an ensight pressure series with filtering and planar mapping (the obliqueAirJet main tutorial). Gate `v2412VibrationShell`.
- `viewFactor` radiation runs cases written by OpenFOAM v2412 without `finalAgglom`: every wall face is then its own radiating surface, as v2412's `viewFactorsGen` writes them (multiRegionHeaterRadiation, externalSolarLoad).
- `volFieldValue` accepts OpenFOAM v2412's `postOperation none`; `mag` and `sqrt` are refused by name.
- `externalWallHeatFluxTemperature` in single-region compressible solvers (rhoSimpleFoam, rhoPimpleFoam, buoyant solvers): modes power, flux and coefficient with layers, `kappaMethod fluidThermo`. OpenFOAM v2412's airRecirculationRoom/steady tutorial now runs.
- Temperature coupling between worlds (OpenFOAM v2412 waterCooler): `compressible::turbulentTemperatureRadCoupledMixed`/`CoupledBaffleMixed` on a `mappedWall` with `sampleWorld` and `sampleDatabase true`, exchanged by `syncObjects`, now also in solidFoam. The waterCooler tutorial (compressibleInterFoam and solidFoam worlds) matches v2412 to 2e-12; new gate `v2412WaterCooler`.
- ESI v2606 gradient rules on v2606 cases: `cellLimited` over `iterativeGauss` gives `cellLimited Gauss linear` (v2606 skips the iterations there), and a bare `iterativeGauss` gradient listed in fvSolution `cache` iterates only when first computed. The v2606 skewnessCavity setups match v2606.
- ESI v2606 thermal shells (`compressible::thermalShell`) run: the v2606 field names without the region suffix (`suffixing`, the `Ts`, `h`, `qs` and `Tprimary` entries) and the faOptions file under `finite-area/` are read. The v2606 hotRoomWithThermalShell tutorial matches v2606. Area-solver dictionaries with regular-expression keys no longer crash the finite-area solvers.
- `vela zeroDimensionalMesh` writes the one-cell mesh of zero-dimensional cases, as OpenFOAM 13 does.

### Changed

- A `PCG`/`PBiCGStab` solve with `DIC` or `DILU` that stops at `maxIter` without converging is now solved again with OpenFOAM's sequential DIC/DILU, with one notice (VelaCFD's multicolour factorisations stall on extreme meshes such as v2412 `windshieldDefrost`'s ice region, which now matches v2412). `VELA_DIC_SEQUENTIAL_FALLBACK=0` turns it off.
- OpenFOAM 13 cases with ISAT tabulation now print an "approximated" notice: VelaCFD runs them with its own table, whose retrieve/grow/add decisions differ from OpenFOAM 13's, so fields agree to about the ISAT tolerance.
- OpenFOAM 13 `incompressibleFluid` cases set an adjustable time step by foamRun's rules (the `maxCo` limit grows by at most `deltaTFactor`, 1.2, a step; no change when nothing limits it).
- OpenFOAM 13 `incompressibleVoF` cases use OpenFOAM 13's own interface compression (as `compressibleVoF` already did) instead of v1912's `cAlpha` compression flux; the two differ where the compressed face value is clipped to [0, 1].
- OpenFOAM 13 rigid-body mesh motion follows OpenFOAM 13's round-off: the quaternion slerp through exp and log, the rotation from the quaternion without normalisation, DBL_EPSILON weight limits, the body distance wave stopped beyond `outerDistance` and the face centre of the swept volumes weighted by projected areas (floatingObject's mesh motion alone went from 1e-9 to 2e-10 of OpenFOAM 13).
- The new faces inside a refined cell start at the point OpenFOAM's hexRef8 starts them (written meshes now list the same face points in the same order).
- `vela refineMesh` cuts non-hexahedral cells in a topological refinement
  with the geometric cut, as OpenFOAM does, instead of refusing them, and
  accepts shared-edge cuts within OpenFOAM's snap tolerance (the last cell
  visited sets the edge's cut).
- The Release workflow now runs the released Windows zip on a real Windows runner and compares the icoFoam cavity with the Linux package. A `windows_only` run on a release that already has its zip re-checks that zip without replacing it.
- The weekly sanitizer workflow also runs the v2412 extrudeMesh, OpenFOAM 13
  snappyHexMesh and OpenFOAM 13 non-conformal gates under AddressSanitizer,
  and the `vela ensemble` gate under ThreadSanitizer (weekly and on manual
  dispatch only, never on pull requests).
- `vela setFields` on OpenFOAM 13 cases with `defaultValues`/`zones` now writes OpenFOAM 13's log (`Zone:` lines, `::Internal`/`::Boundary` messages, its warnings and optional-entry lines), selects zones with every createZones generator, and skips empty patches; short vector lists in OpenFOAM 13 files are written on one line (gate `setFields13`).
- v2412 cases that set `useImplicit true` on a cyclicAMI or cyclicACMI patch field (the implicitAMI tutorial) are now refused by name, instead of running with the interpolated coupling and differing from OpenFOAM.
- `useImplicit true` on a coupled patch condition (v2412's implicit cyclicAMI/cyclic assembly) is now reported as approximated: the coupling runs through the patch interface, as with `useImplicit false`. It used to be reported only as an unread keyword.

### Fixed

- A v2412 cyclicACMI `scale` (the overlap scaled in time) was silently ignored. Solvers other than interFoam now refuse it by name.
- rhoPimpleAdiabaticFoam cases accept pressureInletOutletVelocity velocity patches. In the pressure corrector, HbyA takes that patch's directionMixed assignment (the tangential reference on inflow faces), as in OpenFOAM.
- rhoPimpleAdiabaticFoam no longer validates the turbulence model at start-up, because OpenFOAM's application never does: nut keeps its read values until the first turbulence correction, so the Spalding wall function iterates from the read wall nut.
- Spalart-Allmaras DES models (DES, DDES, IDDES) take nuEff with the current thermo viscosity at the start of each correction, as OpenFOAM's nuEff() does. Compressible cases used the viscosity of the previous correction in the shielding function.
- adjointOptimisationFoam matches OpenFOAM v1912 on the motorBike tutorials. The fixes:
  - patch groups are accepted in objective and sensitivity patch lists;
  - SIMPLE controls are read from each solver's `solutionControls`;
  - averaging is switched off when `startIter` exceeds `nIters`;
  - the turbulence model is validated again before every later primal solve, after the mean fields are reset;
  - the wall-function near-wall distances are kept after design updates;
  - a cached `grad(U)` survives mesh moves until its field changes.
- adjointOptimisationFoam (v2412 cases): each adjoint solver's sensitivities are computed right after its own solution, and null adjoint solvers write no fields, so the written `da` fields match v2412 when there are several adjoint solvers.
- adjointOptimisationFoam (v2412 topology): the STL fluid-solid interface is written at the case's `writePrecision`, as v2412 writes it, instead of 6 digits.
- v2412 adjoint runs write their files as v2412 does: zeroGradient topology design fields (`beta`, `aTilda`, `signedDistances`) without values, `omegaWallFunction` with its `blending binomial; n 2;`, `uniform/volumetricBSplinesDesignVariables` in sensitivity runs, and the zero `pointMotionU`/`cellMotionU` of a Bezier `laplacianMotionSolver`.
- adjointOptimisationFoam: the adjoint eikonal source of `nutUSpaldingWallFunction` walls uses the adjoint velocity the wall holds when that wall is not `adjointWallVelocity` (a fixedValue wall), as OpenFOAM does.
- `vela extrudeMesh` and `vela extrudeToRegionMesh` on v2412 cases read
  `controlDict`'s `DebugSwitches` through a dictionary that had already been
  freed (found by AddressSanitizer). It could crash or wrongly refuse a case;
  results were not affected. The fault came in after 0.8.0.
- `vela snappyHexMesh` on OpenFOAM 13 cases with layers read one entry before
  the start of an array for faceZones without patches (found by
  AddressSanitizer). Only a refusal check used the value; results were not
  affected. The fault came in after 0.8.0.
- RAS models with a wall distance (kOmegaSST and its variants, kkLOmega,
  low-Re kEpsilon) on OpenFOAM 13 cases with non-conformal couples read past
  the end of the wall-distance array on the couples' extra boundary faces
  (found by AddressSanitizer). Those values are not used (results are
  byte-identical with any value there), so results were not affected; the
  read could crash a run. The array now covers every boundary face. The fault
  came in after 0.8.0.
- `vela blockMesh` divides multi-segment gradings and evaluates polyLine/spline edges with OpenFOAM's own arithmetic, so binary meshes (pitzDaily_fused, rutlandVortex2D, surfaceMountedCube, periodicHill) are now identical to the last bit, not just to the ASCII write precision.
- `vela blockMesh` reads a negative grading ratio -r as 1/r, as OpenFOAM does (periodicPlaneChannel's mesh is now identical).
- Decomposed runs of sixDoF and rigid-body mesh motion on overset meshes no longer move the mesh regions that never touch the body, such as an overset background mesh. Solid-body motions that select their cells with a `cellSet` now read each processor's own decomposed set, so they no longer read undecomposed cell labels and crash.
- buoyantBoussinesqSimpleFoam and buoyantBoussinesqPimpleFoam: `calculated` alphat patches now take nut/Prt each iteration, as in OpenFOAM, rather than keeping the value from the file. This changed the heat flux through such a patch wherever the temperature jumps there.
- `vela -postProcess` on buoyantBoussinesqSimpleFoam/PimpleFoam cases now reads `T` (and `alphat`, `p`) of every processed time; before, all times after the first were evaluated with the first time's temperature.
- `vela renumberMesh` and `vela subsetMesh` no longer write a `value` for
  `calculated` point patch fields (OpenFOAM writes their type only).
- `cellLimited` gradients skip a face whose extrapolated change is below OpenFOAM's `small` (as OpenFOAM does) instead of only an exact zero.
- `cellMDLimited` gradients are now OpenFOAM's multi-directional limiter, applied face by face; before, it ran as `cellLimited` with a notice.
- `vela checkMesh` now reports broken meshes as OpenFOAM v1912 does: negative cell volumes and zero face areas, non-orthogonality errors (failing the check), open cells, and the zeroVolumeCells, zeroAreaFaces, nonClosedCells, wrongOrientedFaces and skewFaces sets.
- `vela checkMesh` finds empty and wedge directions as OpenFOAM does (summed patch normals), checks edge alignment on 2-D meshes, gzips its sets with writeCompression on and lists their labels in OpenFOAM's hash-table order; cellZone rows and skewness of coupled faces now match too.
- `vela checkMesh` without `-constant` now checks the first time directory, as OpenFOAM does, instead of the controlDict start time.
- The meshWave wall distance rounds wall-face centres as OpenFOAM does, so near-wall distances match it to the last bit.
- Multi-region runs now print the notices recorded during the run before the summary line (they were only counted).
- CI keeps the OpenFOAM packages in the Actions cache and retries a stalled apt mirror, so gate jobs no longer fail when the Azure Ubuntu mirror is slow.
- Crank-Nicolson `ddt(U)` in decomposed runs and on cyclic patches: the pressure flux correction read its stored `ddtCorrDdt0(U)` past the end of the array on processor and coupled faces, so decomposed runs could differ from run to run and some diverged (the OpenFOAM 13 wave tutorial on 2 processes). Affected releases: v0.3.0 to v0.8.0, for solvers whose pressure equation uses the shared `ddtCorr` flux correction (the pimpleFoam family, the interFoam family and the other p_rgh solvers) with `CrankNicolson` for `ddt(U)` on a case with cyclic, cyclicAMI or processor patches; rerun those cases. The stored derivative now keeps ghost values, taken from the ghosts of U's old levels as OpenFOAM's patch neighbour values are.
- Coded conditions and function objects compile in `dynamicCode/_vela/<name>`: their headers named like OpenFOAM's in `dynamicCode/<name>` (which OpenFOAM's wmake links into its include directory, subdirectories too) broke OpenFOAM's own compile of the same case afterwards. OpenFOAM 13 `wallShearStress` is stored for later function objects, runs at the start time and writes the time column as OpenFOAM 13.
- docs/numerics.md: v2412 comfortHotRoom with the multicolour DILU is still
  on its way to v2412's steady state at the tutorial's end time (there is no
  second steady state), and the coal gate's sequentialDILU difference comes
  from round-off chaos of the clouds in v1912 itself.
- `vela createPatch` and `vela topoSet` read a mesh stored in a time
  directory (the latest up to the start time, as OpenFOAM does) instead of
  constant/polyMesh; `vela subsetMesh` refuses such a mesh. createPatch's
  log prints the new patches' dictionaries in OpenFOAM's form (scalars at
  the stream precision, list tokens spaced).
- `vela createZeroDirectory` writes v2412's `arch` header line in v2412 cases (cavity and snappyMultiRegionHeater now identical).
- `vela createZones` writes OpenFOAM 13's "Create time" lines, the start time when the case has no time directory, and its closing blank line.
- Cutting planes (`surfaces` type `plane`, stored planes for `surfaceFieldValue`) that lie on a layer of mesh faces now give the faces OpenFOAM gives: an edge cut is classified by its intersection fraction, as in OpenFOAM, so where round-off puts the points just off the plane both neighbouring cells give a face (the v2412 squareBend flow rates were 25% off). Surface files named in `distanceSurface` are also read compressed (`<name>.gz`).
- decomposePar: hierarchical decomposition applies the order's multipliers in sequence (as every OpenFOAM release does), label lists use OpenFOAM's `N{v}` and short inline forms, and `freestream` patches always write a `value`.
- OpenFOAM v2412 cases: mappedPatch/mappedWall boundary entries are written in mappedPatchBase's order with their `mappedPatch`/`wall` groups and group lists always sized; every ESI case writes face lists of at most one face on one line.
- OpenFOAM v2412 decomposePar: `surfaceNormalFixedValue` writes its `refValue` without a `value`, and uniform entries of patches without faces keep their own list type (a scalar `refValue` on a vector field).
- OpenFOAM v2412 cases: binary output with `writeCompression on` is written uncompressed with v2412's warning (also for an unknown compression word such as `uncompressed`), generic patch fields space the tokens of their sub-dictionaries too, patch types decomposePar does not load (overset) write their boundary entries token by token, and empty binary mesh lists (points, faces, owner) are written `0` without brackets.
- decomposePar writes the value of `cyclicACMI` patch fields (all dialects; without one in the file, an all-zero field gives zeros and others are refused), and v2412's thermoTools `compressible::alphatWallFunction`/`alphatJayatillekeWallFunction` write Prt, kappa and E only when they differ from the defaults. v2412 meshes with a non-empty cyclicACMI couple are refused (its AMI coverage log is not matched yet).
- `vela decomposePar` refuses Lagrangian clouds in v1912 cases instead of skipping them, and cloud files read `-0` as the label 0, as OpenFOAM does.
- Dictionary entries without a value (`thermo { H2O; }`) are written with the keyword padded, as OpenFOAM writes them.
- `vela decomposePar` negates surface-field values on processor faces seen from the neighbour side only for oriented fields (OpenFOAM 13: fluxes in m3/s or kg/s), as OpenFOAM does; it used to negate every surface field (face velocities `Uf` too).
- OpenFOAM v2412 cases write ASCII lists of up to 10 vectors or tensors on one line, as v2412 does.
- `vela decomposePar` writes the value a `flowRateOutletVelocity` condition without one evaluates (as OpenFOAM's constructor does), writes evaluated values of binary cases correctly (a binary `flowRateInletVelocity` case failed to parse), and refuses a stale `pointLevel`/`cellLevel` shorter than the mesh (OpenFOAM reads past its end).
- decomposePar writes processor zones in the processor's own cell, face and point order (a face in several zones goes to each), as OpenFOAM does.
- Utilities write v2412 Function1 entries in the v2412 form (`constant v`, `table` plus a `<key>Coeffs` dictionary) on v2412 cases.
- decomposePar on v2412 cases keeps thermoTools patch types (coupled temperature, alphat wall functions, ...) generic unless a library that loads thermoTools is in `libs`, as v2412 does (`libs (fieldFunctionObjects)` no longer makes them refused).
- `vela decomposePar` on OpenFOAM 13 cases: with no time option it takes the controlDict start time even without its directory (as OpenFOAM 13's `selectIfPresent`), prints the patch-group warning when `-cellProc` writes `cellProc`, accepts `refinementHistory` constraints when the mesh has no refinement history, and writes `prghEntrainmentPressure` and `outletPhaseMeanVelocity` (`UnMean` as a Function1 dictionary) in OpenFOAM 13's form.
- Decomposed multi-region runs no longer hang when a region has no processor patch on one of the processors.
- CUDA builds: device lambdas moved out of private member functions and constructor lambdas (sequential DILU fallback, momentumError, compressibleInterFoam's coupled wall conductivity).
- Decomposed runs: the `scalarTransport` function object's diffusivity (and its energy form's Cp and kappaEff) on processor faces now takes the neighbour cells' values (they were stale).
- Decomposed OpenFOAM v2412 cases: kOmegaSST uses the serial forms on processor faces, as v2412 does (v1912's processor-face F1 is kept for v1912 cases); windshieldDefrost now matches v2412 on 2 and 4 processors.
- The solidificationMeltingSource field (`<name>:alpha1`) is written with constraint and processor patch types, so OpenFOAM's reconstructPar reads it.
- Decomposed runs: `directionalPressureGradientExplicitSource` no longer stops on processors where its cell zone is empty (OpenFOAM v2412's windshieldCondensation on 4 processors).
- `vela decomposePar` reads OpenFOAM 13's `decomposer` keyword (the older `method` still works).
- `vela ensemble`: the settings a case takes from its files (its OpenFOAM
  dialect, OpenFOAM 13 face-centre and number-reading rules, v2412 forms,
  relaxation time, RAS nutMaxCoeff, user time unit, ...) were kept once per
  process, so an ensemble that mixed OpenFOAM 13 or v2412 cases with v1912
  cases ran some cases with another case's rules, and the results differed
  from running each case alone. Each case now has its own settings, also in
  the threads it starts. Dictionaries and registries that solvers keep for a
  case (films, clouds, mapped-patch links, region meshes) are per case as
  well. Affects 0.7.0 and 0.8.0 for ensembles
  that mix OpenFOAM versions or use relaxation factors that vary in time;
  other ensembles of v1912 cases gave the bytes of single runs. The
  ensemble gate now includes v2412 and OpenFOAM 13 cases.
- `vela extrudeMesh` prints log numbers (bounding box, span, merge distance) at the source case's `writePrecision` once the source case is opened, as OpenFOAM does; the v2412 obliqueAirJet precursor log is now identical (gate `extrudeMesh2412`, new "source" step).
- `vela extrudeMesh`: v2412 `sourcePatches` patterns and patch groups, face normals with OpenFOAM's round-off (tiny point components now identical), v2412 addedCells hash order for large sets, and `sourceFaceZones` refused instead of failing.
- Finite-area convection of vectors now removes the normal component of the convected flux, as OpenFOAM's `fam::div` does; results on curved or bent films (liquidFilmFoam, velocityFilmShell) now match OpenFOAM.
- v2412 finite-area meshes use v2412's geometry: point normals by the face-dual method, edge normals and edge length vectors with v2412's degenerate-edge rules, and skew correction vectors on every edge (v1912 keeps them only on meshes with a skewness ratio of 0.1 or more). Area meshes on curved, warped walls now match v2412.
- Finite-area convection of a vector (`fam::div(phi, Us)`, liquidFilmFoam and faSavageHutterFoam) now takes the normal part of the explicit divergence off the source, as OpenFOAM v1912 and v2412 do. Before, velocities on curved area meshes drifted from OpenFOAM's near steep flow fronts.
- The fileHandler gate compares Lagrangian pair collision records per particle in (origProc, origId) order, the key OpenFOAM looks them up by, so it no longer fails when two runs store the same records in a different order.
- `thermoSurfaceFilm` with `splashBai`: parcels now splash one after another in cloud order, as in OpenFOAM, so the splash parcels' random sizes and directions no longer depend on thread timing when several parcels splash in one step.
- `forces` and `forceCoeffs` in OpenFOAM v2412 cases follow v2412: the sums in the function object's coordinate system (`coordinateSystem` with an axes rotation, `CofR`, forceCoeffs' `liftDir`/`dragDir` axes), the v2412 file layout (unbracketed `total_x total_y total_z` headers, space-separated components; coefficients sorted by name, or the selected `coefficients`), files written at write times, and v2412's log and result names.
- OpenFOAM Foundation cases: `#calc` results in fields and other files read after the `controlDict` are written at the case's `writePrecision`, as OpenFOAM does, not at 6 digits.
- A v1912 case whose controlDict holds a nested `solver` entry (an ODE solver inside a function object) is no longer taken for an OpenFOAM Foundation case, so its utilities run with the v1912 options again.
- OpenFOAM 13 cases read numbers as OpenFOAM 13 does (correctly rounded, where v1912 rounds through long double), so mesh points and field values agree with OpenFOAM 13 to the last bit.
- OpenFOAM 13 and 14 compressibleVoF and compressibleMultiphaseVoF cases with a `T.<phase>` field that differs from `T` are refused. OpenFOAM starts the phase's density from `T.<phase>`, while VelaCFD started from `T` and skipped the file without a word.
- `freestreamPressure`: the normal gradient comes from the condition's coefficients, also after a field relaxation blended its face values, as OpenFOAM (the gradient of p on free-stream patches, e.g. in `momentumError`).
- `L` and `I` of `turbulenceFields` add SMALL to their denominators, as OpenFOAM.
- Sampled triSurfaceMesh and distance surfaces read gzipped surface files (`<name>.gz`).
- A function object whose constructor fails in OpenFOAM (a `stabilityBlendingFactor` whose mesh-quality field is missing, say) is now dropped with a notice and the run goes on, as OpenFOAM's functionObjectList does; before, VelaCFD stopped. A dropped `stabilityBlendingFactor` keeps its zero blending field, so a `localBlended` scheme takes its second scheme everywhere, as in OpenFOAM (the v2412 pisoFoam/LES/motorBike tutorial).
- A function object's `writePrecision` now sets the precision of its tables (it was the case's), `surfaceInterpolate` skips listed fields that do not exist, as OpenFOAM, and the volFieldValue/surfaceFieldValue `CoV` of a zero mean is 0 (OpenFOAM divides by mean + ROOTVSMALL), not nan.
- `vela ensemble` no longer crashes now and then with a double free: each host thread keeps its own registry of shared GAMG hierarchies, instead of all threads changing one list without a lock.
- Stored gate references named like OpenFOAM output (`postProcessing/`, `processor*/`, `*.log`) under `tests/*/data/` are no longer ignored by git, and `run_gates.py --check` fails if .gitignore would ignore them again or if a data folder that a gate script names is missing or empty.
- `smoothSolver` with `GaussSeidel`/`symGaussSeidel`: a solve whose colour-order sweeps diverge (residual 1000x its initial one, or maxIter reached above it) stops early and is solved again with PBiCGStab and DILU (GPU-parallel), or in OpenFOAM's natural cell order if that diverges too; the equation keeps the replacement (one notice; `VELA_DIC_SEQUENTIAL_FALLBACK=0` turns it off). The rhoPimpleFoam RAS cavity refined to 80x80 cells used to stop on an unphysical temperature at step 29 and now matches OpenFOAM v1912 (gate `gaussSeidelFallback`).
- On OpenFOAM v2412 cases the hPolynomial enthalpy is now relative to `Href` (default 0) at `Tref` (default 298.15 K), as v2412 has it, so the absolute enthalpy leaves out `Hf`. Liquid evaporation with `enthalpyDifference` now cools droplets as v2412 does: the recycleParticles tutorial's droplets had cooled about 6x more slowly. Gate `hPolynomialV2412`.
- A relative `$<file>!<keyword>` inside an `#includeFunc` file (OpenFOAM 13 cylinder: `magUInf $../0/U!Uinlet;`) is read from the file's own directory, not one level above the case.
- `#includeFunc` in OpenFOAM.com cases now reads the function-object template (from `<case>/system`, the OpenFOAM etc directory, or a built-in copy of the simple field templates) and applies its positional and named arguments, as OpenFOAM does, instead of skipping it with a warning.
- `#include`, `#includeIfPresent` and `#sinclude` inside a value (OpenFOAM 13 engine2Valve2D: `times ( #include "$FOAM_CASE/constant/meshTimes" );`) put the file's tokens in place, as OpenFOAM does; they were refused as an unexpected directive.
- Case files read without a case directory (for example `system/controlDict` read by blockMesh) resolve `<case>`, `<system>` and `<constant>` include tags against their own case, as OpenFOAM does.
- docs/install.md now records that the 0.8.0 CUDA package was run on an NVIDIA A100 and the released Windows zip under Wine, and drops the note that the zip would be attached later.
- docs/install.md now records that the 0.8.0 Windows zip was run on real Windows.
- interfaceTrackingFvMesh: the control points created at the first step now take OpenFOAM's start-up move (by the volume the surface rebuilt from the face centres sweeps), so a free surface that does not start flat moves as in OpenFOAM. The v2412 sloshing2D tutorial now matches v2412 (1.2e-3 before, 2.6e-10 now).
- Jump conditions on `cyclic` and `cyclicAMI` patches (fans, `fixedJump`)
  no longer lose part of their source in cells with several jump faces: the
  faces of a cell wrote the cell's source at the same time.
- LES models kEqn, Smagorinsky (and SmagorinskyZhang), WALE and the Euler phase kEqn read the filter width past the end of its array when they set nut on the ghost cells of cyclic and processor patches (found with AddressSanitizer on the decomposed pitzDailyMapped case). nut's ghost values were overwritten afterwards; Smagorinsky's and WALE's derived k kept the values computed from the stray reads in its ghost slots. nut is now set on the owned cells and the derived k's ghosts are exchanged.
- A linear solver with `maxIter 0` now skips the solution of that equation altogether, as OpenFOAM's `fvMatrix::solveSegregatedOrCoupled` does (the field and its boundary values stay as they are, nothing is logged); Vela used to run one iteration. The v2412 thermocoupleTestCase tutorial freezes its air temperature this way.
- `vela mergeOrSplitBaffles` lists the fields it reads grouped by type, in OpenFOAM's order.
- Mesh files now have OpenFOAM's exact layout in every dialect: v1912 headers carry `arch` only in binary files (after `class`), v2412 headers put the `note` before `class`, short and uniform lists are written on one line (`8(...)`, `6{0}`), longer and binary lists start after a blank line, and an empty neighbour list is `0()`; byte-identical to v1912 and v2412 blockMesh on single-block meshes in ASCII and binary.
- Numbers written as `-0` (no decimal point) are read as `0`, as OpenFOAM reads them (as a label), so meshes and fields copied from such files no longer keep a negative zero.
- OpenFOAM 13 compressibleVoF ballValve (moving non-conformal couples, cavitation, realizableKE) now matches OpenFOAM 13: the moving couples are restitched at each move, the velocity Uf is re-interpolated on restitched faces, and the pressure bound sees the current neighbour values across couples. New gate `foundationBallValve`.
- Limited schemes on vectors (limitedLinear, vanLeer, ...) take the gradient of magSqr(U) with the scheme of `grad(magSqr(U))`, as OpenFOAM does, not `grad(U)`'s (it differed only when `grad(U)` had its own scheme, such as `cellLimited`).
- OpenFOAM 13 realizableKE: the wall cells of stitched walls are constrained by their wall-area fractions, and epsilon is bounded with OpenFOAM 13's boundEpsilon (also before each nut update).
- `#calc` accepts OpenFOAM 13's `$<file>!<keyword>` variables (such as
  `$blockMeshDict!diameter` in the moodyChart tutorial).
- OpenFOAM 13 chemistry with `cpuLoad true` no longer stops `-strict` runs (aachenBomb): OpenFOAM 13 only times the cells for its load balancer and writes nothing.
- Foundation cases with chemistry ran v1912's concentration-based chemistry (the burning reverseBurner gas was 4 % off in CO2 after 20 steps). OpenFOAM 13's `ode` chemistry solver and the TDAC method are now refused instead of running the v1912 way, and the chemistry no longer needs v1912's `equilibriumRateLimiter` keyword.
- `vela createBaffles -region <name>` logs "Create mesh <name> for time = ..." as OpenFOAM does.
- OpenFOAM 13 `multicomponentFluid` cases with clouds predict `alphat` at the start of the step (as the fluid module does) instead of after the turbulence update, and a steady cloud's `patchInjection` no longer asks for `duration`. `verticalChannelLTS`'s gas phase now matches OpenFOAM 13 to round-off up to the first cloud solve.
- OpenFOAM 13 Lagrangian clouds are written as OpenFOAM 13 writes them: each
  field's boundary conditions and sources (with the size distribution's
  random generator state), the models' `uniform/<model>State` dictionaries and
  the `cloudSurfaceDistribution` sums, so OpenFOAM 13 can continue a VelaCFD
  run. Dimensionless clouds fields are written with `[]` dimensions.
- OpenFOAM 13 `compressibleVoF`: the first pressure corrector of a run now takes p_rgh_0 after the pressure conditions update, as OpenFOAM 13 does. A `prghTotalPressure` patch read without a `value` entry left the phases' density on that patch off by its whole hydrostatic difference (6.6e-5 on the damBreak tutorial's atmosphere), which reached k, U and T by the second step (damBreak 1.4e-7 -> 2e-10).
- A decomposed run with a `flowRateInletVelocity` `meanVelocity` (or
  profiled) inlet no longer hangs when some processors hold none of the
  inlet's faces: every processor now joins the inlet's global sums
  (OpenFOAM 13 `multiRegion/CHT/coolingSphere` on 4 processors).
- `vela decomposePar` and `reconstructPar` on OpenFOAM 13 cases keep a
  `flowRateInletVelocity` inlet's `meanVelocity`, `profile` and `alpha`
  entries and write them as OpenFOAM 13 does (they were dropped, so the
  decomposed case lost its flow rate).
- OpenFOAM 13 `incompressibleDenseParticleFluid` cases now run the module's
  own fluid-particle coupling and turbulence and the OpenFOAM 13 MPPIC
  predictor-corrector motion; the five tutorials match OpenFOAM 13 (gate
  `foundationDense`).
- OpenFOAM 13 vanAlbada and vanAlbadaV clip the TVD ratio at 0 before the limiter (v1912 does not). Coded code expands the `$variables` of its dictionary (as OpenFOAM's dynamicCode), and `#include "constants.H"` gives `Foam::constant::thermodynamic` (RR, Pstd, Tstd of the run's dialect); a wallShearStress function object's field can be looked up by later function objects. OpenFOAM 13's shockFluid/diffuserIntake tutorial runs and matches.
- OpenFOAM 13 EDC: the fine-structure kappa takes nu = mu/rho of the thermo (not the solver's continuity density) and the chemistry runs OpenFOAM 13's old-time integration over tauStar (it ran the v1912 one). DLR_A_LTS without tabulation now matches OpenFOAM 13 (T 7.7e-3 K off before, 1e-5 K now). Gate foundationChemistry13 case edc.
- OpenFOAM 13 cases: walls whose temperature is zeroGradient, fixedGradient or mixed (coupled walls included) now build the energy gradient with the face cells' energy at the cells' own pressure, as OpenFOAM 13 does. With an equation of state whose enthalpy depends on pressure (rhoConst, Boussinesq, incompressiblePerfectGas, ...) this adds `deltaCoeffs*(h(pw, Tw) - h(pc, Tw))`. The multiRegion shellAndTubeHeatExchanger tutorial (water, rhoConst) goes from 3e-5 K to 7e-11 against OpenFOAM 13 after 3 steps. v1912 and v2412 cases are unchanged.
- `mappedWall` patches with `method intersection` were mapped silently from the nearest face, and a `meshToMesh` topology changer in a foamMultiRun region was silently never applied; the first now couples over the face overlaps and the second is refused.
- `entrainmentPressure` without a `value` entry now starts from `p0`, as OpenFOAM 13 does (incompressibleFluid/ballValve); before, it was an error.
- OpenFOAM 13 EulerImplicit chemistry sized its per-cell work space one temperature-pressure vector short, writing past the end of the buffer in the last cells (heap corruption on small reacting cases).
- OpenFOAM 13 isothermalFilm cases run decomposed (and with cyclic patches) and match OpenFOAM 13's own decomposed runs: the film's face loops now read processor neighbours, and the contact line takes their thickness as OpenFOAM 13 does. Lookup-table injection in decomposed runs injects from the processor that holds each position instead of stopping.
- OpenFOAM 13 film regions coupled to a fluid or compressibleVoF region (mappedFilmSurface) now run decomposed: film surface faces and their fluid faces may be on different processors (the coupling values are exchanged between processors), and the film wall face of each surface face is found with the right face numbering in decomposed runs (a drop landing next to a processor boundary reached the film twice). Gate foundationFilmClouds compares 2-processor runs, with the film split like the box and across it, with OpenFOAM 13's own decomposed runs.
- OpenFOAM 13 film cases: a `turbulentInlet` film thickness now uses OpenFOAM 13's random generator, one draw per face component (v1912 combines two), and the film's `alpha` inlet takes the new thickness every step, as OpenFOAM 13's `==` does on fixed-value patches (it kept the first step's). rivuletBox and rivuletPanel now match OpenFOAM 13 to 6e-13 after 20 steps; they were 4e-2 off.
- `fixedMean` without a `value` entry starts from the scaled cell values, as OpenFOAM 13 evaluates it at construction (it started from zero, which set `limitPressure`'s factors to zero and gave NaN in OpenFOAM 13's `helmholtzResonance`, which now matches).
- OpenFOAM 13 `fluid` on moving meshes uses OpenFOAM 13's pressure corrector (Vela used the v1912 one on every dynamic mesh: 1e-5 off from the second outer corrector, even with the mesh at rest), and its moving non-conformal couples are stitched again at every move (they ran as cyclicAMI pairs), with rhoUf mapped across each new stitch.
- `incompressibleFluid` cases (OpenFOAM 13) with `adjustTimeStep` follow
  foamRun's time step rule: no Courant limit without `maxCo`, and a first
  step from rest is no longer stretched to fit the write times.
- OpenFOAM 13 unit conversions written as `[dims : exponents : multiplier]` (as OpenFOAM 13 writes a `Function1` value's units, e.g. `[0 0 1 0 0 0 0 : : 0.0027777777777777779]`) are now read, instead of failing to parse.
- OpenFOAM 13 cases: `streamlines` and the field expressions (`reconstruct`, `uniform`, `tr`, `multiply`) are executed and written at the start time too, as OpenFOAM 13's functionObjectList::start does; `vela foamPostProcess` executes them at each time only, as OpenFOAM 13's foamPostProcess does.
- OpenFOAM 13 fixedTemperature and fixedValue fvConstraints ignore
  `timeStart` and `duration`, as OpenFOAM 13 does (it never reads them).
- OpenFOAM 13 `#includeFunc` arguments with spaces, such as `direction=(0 0 1)`, keep them in
  Foundation cases; `foamPostProcess -func` takes the OpenFOAM 13-only function objects.
- An OpenFOAM 13 `#includeFunc` whose configuration file is not found was dropped without a word; it is now
  reported as ignored (an error with `-strict`). VelaCFD carries the `reconstruct`, `streamlinesLine`,
  `streamlinesPatch`, `patchAverage`, `patchIntegrate` and `patchFlowRate` configurations for runs without an
  OpenFOAM 13 installation.
- `#includeModel parcelCloud(...)` and the other Lagrangian-library cloud models in `constant/fvModels` were silently skipped, so OpenFOAM 13 cases ran without their cloud even with `-strict`; they now expand to the cloud model, which runs or is refused by name.
- OpenFOAM 13 `#includeModel` and `#includeConstraint` of a configuration file (the case's `constant/` or `system/`, then `etc/caseDicts/fvModels` or `fvConstraints`) are expanded as OpenFOAM 13 expands them. Before, such a model was dropped with only a parser warning, so a case like moodyChart ran without its source. A name that matches no file is now an error.
- OpenFOAM 13 `semiImplicitSource` takes a Function1 of time (coded, table, ...) for `explicit` and `implicit`, and an fvModel's `selectionMode cellZone` keeps its `cellZone`.
- A steady OpenFOAM 13 run with `nOuterCorrectors` above 1 now says (approximated) that VelaCFD does one outer iteration per time step.
- OpenFOAM 13 incompressibleVoF cases now take OpenFOAM 13's first-step old
  density and its once-per-step Crank-Nicolson ddt0 update. Cases that
  start with a moving interface were up to 50% off in U after one step;
  parshallFlume now matches OpenFOAM 13.
- OpenFOAM 13 multicomponentFluid: the conditions of the species that are not solved (the inert specie) are evaluated every step, as OpenFOAM 13 does.
- OpenFOAM 13 `createBaffles`: mapped baffles with a `neighbourPatch` are written in OpenFOAM 13's form (`neighbourRegion`, `neighbourPatch`, `transformType`, group `mapped`).
- OpenFOAM 13 `interfaceCompression` phase-fraction walls are evaluated from the cells when the field is read, as OpenFOAM 13 does, instead of keeping the file's value until the first update. A floating or planing body that starts in water (planingHullW3) no longer takes air density on its wet faces in the first rigid-body solve.
- OpenFOAM 13 cases: `isoSurface` surfaces are cut as OpenFOAM 13 cuts them (cutPolyIsoSurface of the iso field's point values, polygons per cell; `zone` and cell data with `interpolate false`), `#includeFunc patchSurface(...)` and `isoSurface(...)` work without an OpenFOAM 13 installation, surfaces are also written at the start time, and the fields of a surface follow the `fields` list (scalars first), all as OpenFOAM 13 does.
- OpenFOAM 13 `isothermalFluid` cases solve no energy equation, as OpenFOAM 13 does, so `potentialFreeSurfaceOscillatingBox` (no `div(phi,e)` scheme) runs instead of stopping.
- OpenFOAM 13 `waveSurfacePressure` sets p_rgh to -rho (g & zeta), as OpenFOAM 13 does (v1912's kinematic form has no rho), so `potentialFreeSurfaceOscillatingBox` matches OpenFOAM 13.
- OpenFOAM 13 cases with kkLOmega use OpenFOAM 13's fTaul and natural-transition viscosity, so `incompressibleFluid/elipsekkLOmega` matches.
- OpenFOAM 13 LaunderSharmaKE: epsilon is bounded below by Cmu k²/(nutMaxCoeff nu) on cells and boundary faces when the model is built, before each nut update and after each epsilon solve, as OpenFOAM 13 does (OpenFOAM 13's nacaAirfoil tutorial: nut gap 1.3 → 1e-3 after one step). The foundationFluidRAS gate now includes LaunderSharmaKE.
- OpenFOAM 13 legacy-application cases run with `-solver` (laplacianFoam, porousSimpleFoam, rhoPorousSimpleFoam, ...) are recognised by their controlDict (no `application`, no header `version`) and run in the Foundation dialect, so their face centres follow OpenFOAM 13 on non-planar faces; laplacianFoam and scalarTransportFoam read `DT` from `constant/physicalProperties` when there is no `transportProperties`. The flange and both angledDuctImplicit tutorials now match OpenFOAM 13.
- Legacy applications run on OpenFOAM 13 cases (openfoam.org banner, no foamRun module) now use OpenFOAM 13's face-centre rule and number reading, and legacy laplacianFoam reads DT from constant/physicalProperties: the flange tutorial now matches OpenFOAM 13 (it was refused, and warped faces moved T by 4e-5).
- Legacy applications on OpenFOAM 13 cases read the case's fvModels and fvConstraints files (translated as for the solver modules) instead of refusing them, and find the energy variable in constant/physicalProperties (rhoPorousSimpleFoam angledDuctImplicit now runs).
- Legacy applications on OpenFOAM 13 cases follow OpenFOAM 13's thermophysical (Avogadro constant, hConst/eConst reference temperature, alphaEff), momentum transport (RAS forms, viscous stress) and thermophysical transport (alphat predicted at the start of each iteration) rules, and rhoPorousSimpleFoam forms OpenFOAM 13's interpolate(rho)*flux(HbyA). adjointShapeOptimisationFoam (OpenFOAM 13's name) runs. The rhoPorousSimpleFoam, porousSimpleFoam and adjointShapeOptimisationFoam tutorials now match OpenFOAM 13.
- OpenFOAM 13 `bound()` (k, epsilon, omega floors in Foundation cases) forces
  every patch value, fixed values included, from the clipped cells.
- OpenFOAM 13 LES models (and DES) bound k (and omega) at OpenFOAM 13's
  default `kMin` small (2.2e-16) instead of v1912's 1e-15.
- OpenFOAM 13 cases now follow OpenFOAM 13's LES rules: `small` is DBL_EPSILON in WALE's denominator, in dynamicKEqn's KK bound (now also applied in its nut update), as the LES filter width on the boundary and as the LESModel kMin default; LES and Spalart-Allmaras/Reynolds-stress wall functions take OpenFOAM 13's nearest-wall distance. pitzDailyLES, channel395 and cyclone now match OpenFOAM 13 (new gate foundationLES).
- OpenFOAM 13 `*LookupTableInjection`: the injected parcels' `origId`s start after one id per table entry, as OpenFOAM 13 takes an id for the particle that locates each position.
- OpenFOAM 13 clouds: `<kind>LookupTableInjection` injected no parcels (now OpenFOAM 13's parcel count and mass, the random injector per position and one particle id per injector location); `patchPostProcessing` writes the parcel property header even without hits and a blank after the processor number; `facePostProcessing` and `particleCollector` surfaces are OpenFOAM 13's legacy VTK files (ASCII unless `writeFormat binary`). The filter tutorial now matches OpenFOAM 13 (gate case foundationClouds/lookup).
- OpenFOAM 13 `vela createPatch` no longer renumbers face zones (OpenFOAM 13 leaves their labels), `vela splitBaffles` writes the topology-change owner note, and `vela blockMesh -dict <path>` logs the dictionary's absolute path as OpenFOAM 13 does.
- Restarting an OpenFOAM 13 case with an engine `userTime` read the stored time step in crank angles as seconds.
- Mapping boundary values between meshes could run out of memory on sliver faces (a closed valve gap).
- OpenFOAM 13 `meshToMesh` swaps of meshes with non-conformal couples now map cells and patch faces by the overlaps of the poly meshes, as OpenFOAM 13 does. The stitched geometry gave cells next to a couple false overlaps with cells they only touch along an edge, and it mapped original patches by their small uncovered remainders. New cells that overlap no old cell now take the cells of the nearest covered ones by OpenFOAM's stabilisation wave (distance to the faces between covered and uncovered cells), not by a relaxation over neighbouring cell centres. In engine2Valve2D the old relaxation filled the opening valve gap from the cylinder side (52.7 kPa against 100 kPa).
- Cell-volume intersection (mapFieldsPar `intersection`, mapFields function objects, meshToMesh swaps) could count up to a sixth too much overlap between two cells whose faces coincide within round-off; faces within 1e-10 of the cell size now count as coplanar.
- OpenFOAM 13 `fluid` and `XiFluid` cases on moving meshes set the `fixedFluxPressure` and `fixedFluxExtrapolatedPressure` gradients from the absolute flux, before it is made relative to the mesh, as OpenFOAM 13 does (v1912 and v2412 cases keep the relative flux). On a moving piston the old order put the full piston speed into the cells next to it.
- OpenFOAM 13 `fluid` cases on moving meshes add OpenFOAM's mesh-motion pressure work, `div(interpolate(rho)*meshPhi, p/rho)`, to the energy equation. Without it a deforming mesh (a piston) gave no expansion cooling and differed by percents; a rotating mesh differed slightly.
- OpenFOAM 13 `incompressibleVoF` on moving meshes now matches OpenFOAM 13 to round-off with Crank-Nicolson time stepping. The mass flux is `alphaPhi1 rho1 + (phi - alphaPhi1) rho2` with the end-of-step flux, the mesh flux's old level is first created (a copy of the current one) when the Crank-Nicolson mesh flux asks for it, and `noSlip` walls on a moving mesh take the normal mesh-flux velocity, as in OpenFOAM 13.
- The `waveForcing` fvModel now runs on moving meshes and with `lambdaCoeff`/`lambdaBoundaryCoeff` (OpenFOAM 13's `floatingObjectWaves`); `writeForceFields` is ignored with a notice.
- OpenFOAM 13 MRF: the boundary flux on rotating (MRFnoSlip) walls is made
  relative (`phi - (Omega x r) . Sf`), as OpenFOAM 13's MRFZone does,
  instead of zeroed as in v1912. This matters where HbyA keeps its
  extrapolated value on the wall (fixedFluxExtrapolatedPressure): the
  pressure gradient on the rotor was zero instead of following the flux.
- OpenFOAM 13 steady incompressibleFluid cases whose PIMPLE loop has more
  than one outer or pressure corrector now run the PIMPLE loop, as
  OpenFOAM 13 does, instead of SIMPLE. simpleRushtonMRF now matches
  OpenFOAM 13 (1e-11 after the first iteration; it differed by 0.88 in U).
- OpenFOAM 13 steady `foamMultiRun` cases stop when every region's `residualControl` is met, as OpenFOAM 13 does ("PIMPLE solution converged in N iterations"). Solid regions are checked under `e`. Before, Vela ran them to `endTime` (circuitBoardCooling: 5000 iterations where OpenFOAM 13 stops at 1946).
- OpenFOAM 13 multicomponentFluid cases without buoyancy (SandiaD_LTS) now run the radiation fvModel; before, the radiation model was silently left out. MarshakRadiation's `T` entry is read.
- OpenFOAM 13 incompressibleMultiphaseVoF cases in a closed domain no longer set a pressure reference level, as OpenFOAM 13 does not either (mixerVessel2DMRF's pressure level was 0.6 Pa off).
- OpenFOAM 13 moving non-conformal couples: a `movingWallVelocity` original patch takes the motion of its unstitched face centres (it took the stitched ones, 7e-8 after one step of rotatingCube), and laminar incompressibleVoF runs are no longer refused as a turbulence model with a wall original patch.
- OpenFOAM 13 non-conformal couples with turbulence: the near-wall distance wave crosses the stitched couple faces, as OpenFOAM 13's does, the wall functions' wall-cell fractions follow every re-stitch of a moving couple, and OpenFOAM 13 wall distances measure to the moved walls, so turbulence models with a wall original patch on a moving couple are no longer refused. `entrainmentPressure` without a `value` starts at `p0`, as in OpenFOAM 13.
- OpenFOAM 13 wall distances on moving non-conformal couples: the wave now crosses a sliding `nonConformalCyclic` face one side at a time, so a cell keeps its nearer wall unless the other side's wall is more than 1 % nearer at the face (it could pick a wall across the couple that OpenFOAM 13 does not, 1e-3 in epsilon at corner cells).
- OpenFOAM 13 cases: the model wall distance (`wallDist` meshWave) leaves
  out wall faces that non-conformal couples cover to below `minFaceFraction`
  (default 0.1) of their area, as OpenFOAM 13 does.
- OpenFOAM 13 cases: the `yPlus` function object uses the turbulence model's
  near-wall distance, which follows moving and restitched meshes (it used a
  distance computed once from the unstitched mesh, 2.5 times too large on
  covered wall faces of ballValve).
- OpenFOAM 13 cases write patchPostProcessing records in OpenFOAM 13's layout: the parcel type's fixed property list as the header, then the parcel's own output (barycentric coordinates, `behind nBehind`, `moving` as true/false, no `position` or `mass0` column for single-phase reacting parcels).
- OpenFOAM 13 timeVaryingMappedFixedValue: the planar interpolation breaks
  ties with OpenFOAM 13's random generator, as OpenFOAM 13 does.
- OpenFOAM 13 probes outside the mesh were refused; they now get OpenFOAM 13's warning and keep their column with
  its -vGreat value (helmholtzResonance).
- OpenFOAM 13 cases take the turbulent Prandtl number from
  thermophysicalTransport only (1 when the file is absent), as OpenFOAM 13
  does; a `Prt` left in the momentumTransport model coefficients is no longer
  used (DLR_A_LTS: T 1.4% -> 2.5e-4 of OpenFOAM 13 after one step).
- OpenFOAM 13 cases: the `radiation` fvModel alone decides whether radiation runs (OpenFOAM 13 never reads the `radiation on|off` switch), and the radiation energy source uses Cpv as of the last thermo update, as OpenFOAM 13 does.
- v1912 cases with radiation solve it before the energy boundary update again (the order changed by the OpenFOAM 13 reverseBurner work broke the fire and pyrolysis gates).
- OpenFOAM 13 RAS models default kMin, epsilonMin and omegaMin to small
  (machine epsilon), and kkLOmega uses OpenFOAM 13's rootVSmall
  (elipsekkLOmega now matches).
- OpenFOAM 13 foamMultiRun: a fluid region's meshToMesh swap meshes (`constant/meshes/<time>/<region>/polyMesh`) now move with `constant/<region>/dynamicMeshDict`, so their non-conformal couples are stitched again as moving couples (face fields carried across the new stitch, rho*U re-interpolated onto the couple faces). multiRegion/CHT/engine2Valve2D now matches OpenFOAM 13 over 20 steps (U 1.2e-8; it differed by 7.5e-5 from the second step).
- OpenFOAM 13 cases with Reynolds-stress models (LRR) use OpenFOAM 13's
  stress flux, coupling factor and epsilon bounds, and adjustPhi counts
  cyclic fluxes as OpenFOAM 13 does (ductSecondaryFlow runs).
- OpenFOAM 13 `sets` with cellPoint interpolation next to translational cyclic patches: matched points take the weights and values of both sides, as OpenFOAM 13's volPointInterpolation does, instead of being refused. The incompressibleFluid planarPoiseuille tutorial now runs and matches OpenFOAM 13.
- OpenFOAM 13 `sets` sampling now finds fields that an earlier function object stores, such as `wallHeatFlux` (biconic25-55Run35 samples it); before, it warned that it could not find them and left the column out.
- OpenFOAM 13 `shockFluid` cases with local time stepping (biconic25-55Run35)
  now run as OpenFOAM 13 does: rDeltaT comes from the PIMPLE dictionary's
  maxCo (default 0.8), maxDeltaT, minDeltaT and rDeltaTSmoothingCoeff with
  the previous step's fluxes, and the run logs the flow time scales. Viscous
  `shockFluid` runs also take OpenFOAM 13's forms of the maxwellSlipU
  curvature term (muEff applied to the stress), of the energy equation (one
  solve, the thermo corrected once) and of the stress work (the momentum
  matrix flux at the walls).
- OpenFOAM 13 solid regions use OpenFOAM 13's isotropic heat flux (`-fvc::laplacian(kappa, T) - fvm::laplacianCorrection(kappa/Cv, e)`): the non-orthogonal correction now sees the wall temperatures just evaluated. OpenFOAM 13's multiRegion/CHT/shellAndTubeHeatExchanger (snappy layers) now matches OpenFOAM 13 (its solid was 5e-2 off after 5 iterations).
- OpenFOAM 13 cases: a `freestreamPressure` patch keeps its file values until the first pressure solution, and `kEpsilon`/`kOmegaSST` bound epsilon/omega on the faces of assignable patches too (the atmospheric inlet keeps its profile), as OpenFOAM 13 does; the stackPlume tutorial's flow now matches OpenFOAM 13 (epsilon was 28% off after one step). `$<file>!<keyword>` variables (`${${FOAM_CASE}/0/T!TWind}`) and the tutorials' `"${${FOAM_CASE}/system/..."` include paths are read. New gate `foundationStackPlumeFlow`.
- OpenFOAM 13 steady buoyant `fluid` cases: the density is updated from the
  thermo before the pressure equation, the net pressure-buoyancy force is
  relaxed instead of p_rgh, alphat is predicted at the start of each
  iteration, alphatJayatillekeWallFunction uses OpenFOAM 13's form (no heat
  flux term), and the density field is written, as OpenFOAM 13 does.
- OpenFOAM 13 steady `solver fluid` cases now follow OpenFOAM 13's steady corrector: the energy equation reads the kinetic energy K stored after the momentum predictor and the pressure corrector (it read the initial K before), the corrector starts from the relaxed thermodynamic density, the closed-volume pressure level comes from the thermo's density, and a compressible thermo sets no pressure reference level. squareBendLiqSteady now matches OpenFOAM 13 to round-off.
- OpenFOAM 13 steady `fluid` cases: the energy equation takes `fvc::div(phi, K)` of the K that the momentum predictor has just set, as OpenFOAM 13 does. Since the steady buoyant and multi-region forms it used the K of the previous pressure correction, so the temperature of aerofoilNACA0012Steady never changed. The foundationFluidRAS gate gains a steady channel case.
- OpenFOAM 13 cases: enthalpy now includes the equation-of-state departure (`Boussinesq`, `rhoConst`, `incompressiblePerfectGas`, `perfectFluid`), `compressible::alphatJayatillekeWallFunction` uses OpenFOAM 13's form (it gave zero wall alphat), and an MRF zone in a region of a multi-region case reads the region's `U` for its `MRFnoSlip` patches (it read the case's top-level `0/U`).
- OpenFOAM 13 `eddyDiffusivity` and `Fourier` heat flux now use OpenFOAM 13's temperature-gradient form (`-fvc::laplacian(kappaEff, T) - fvm::laplacianCorrection(alphaEff, he)`); Vela used the unity-Lewis `fvm::laplacian(alphaEff, he)`, which differs near coupled walls (`coolingCylinder2D` was 1e-2 K off after two steps).
- OpenFOAM 13 cases: `bound()` sets a non-positive face value to its bounded cell's value (OpenFOAM 13), not to the lower bound, and a `zeroGradient` `p_rgh` keeps its `p - rho gh - pRef` value until the first pressure solve, as OpenFOAM 13's `constrainPressure`.
- OpenFOAM 13 `surfaceFieldValue` with `weightField` or `weightFields` now weights `sum`, `sumMag`, `orientedSum`, `average`, `areaAverage`, `areaIntegrate` and the `areaNormal` operations by the product of the weight fields, as OpenFOAM 13 does; the weights were ignored for these operations (the waterChannel tutorial's water flux monitors summed the air too).
- OpenFOAM 13 cases: `system/functions` now replaces the controlDict's `functions` (VelaCFD ran the
  controlDict's instead), and `foamPostProcess -func` expands any OpenFOAM 13 function configuration file.
- OpenFOAM 13 table Function1s read `units ([x-unit] [value-unit])` (for example a rotation speed table in `[rpm]` over `[s]`), which VelaCFD ignored.
- OpenFOAM 13 thermoCloud parcels whose composition is a liquid (VoF clouds) take the carrier liquids' Cp at the cell pressure and the parcel temperature, as OpenFOAM 13 does; such clouds were refused.
- OpenFOAM 13 transonic pressure correction (`PIMPLE { transonic yes; }`)
  for multicomponent and cloud cases, with OpenFOAM 13's zero flux on
  fixedFluxPressure patches, and binaryAbsorptionEmission radiation with
  OpenFOAM 13's model names (simplifiedSiwek now gets past both).
- OpenFOAM 13 PIMPLE `transportCorrectionFinal` no longer stops `-strict` incompressibleFluid runs (planarCouette, planarPoiseuille, planarContraction) with an unread `turbOnFinalIterOnly`.
- OpenFOAM 13 kEpsilon and kOmegaSST now also apply their lower bound on
  epsilon and omega (`max(epsilon, Cmu k^2/(nutMaxCoeff nu))`,
  `max(omega, k/(nutMaxCoeff nu))`) to the patch values, as OpenFOAM 13's
  field assignment does: zeroGradient, slip, calculated and inletOutlet
  patches take the bounded value, so nut on those patches matches.
  wingMotion2D_transient (slip top and bottom) went from a 2e-6 pressure
  difference after the first step to round-off.
- OpenFOAM 13 cases: kOmegaSSTLM corrects ReThetat and gammaInt before k and omega, `bound()` also sets every patch value (a fixed zero wall k becomes the cell value), and RAS models bound k at OpenFOAM 13's kMin (DBL_EPSILON). The T3A tutorial now matches OpenFOAM 13 (gammaInt was 88% off).
- OpenFOAM 13 shockFluid: the energy equation takes its conductivity, and the energy and momentum matrices their non-orthogonal corrections, from the fields before the step's update. diffuserIntake now matches OpenFOAM 13 (T and p were 2e-3 off after 2 steps).
- OpenFOAM 13 meanVelocityForce: the velocity correction no longer re-evaluates U's boundary values (OpenFOAM 13 leaves a symmetryPlane's values from the solve), and OpenFOAM 13's adjustPhi counts cyclic patch fluxes, so a periodic case with fixedFluxExtrapolatedPressure walls no longer stops with "Continuity error cannot be removed". ductSecondaryFlow now runs and matches OpenFOAM 13 (was stopped on its second iteration; the stress next to the symmetry planes was 4e-5 off).
- OpenFOAM 13 compressible cases with backward ddt: on the run's first step only a field's first time derivative is Euler (OpenFOAM 13's backward scheme takes the old-old level, which every backward evaluation creates, as present from then on), so the pressure equation's ddt(rho) after the density equation, the outer correctors, and p and U behind an advective or waveTransmissive outlet are already backward; and LES models bound k at OpenFOAM 13's kMin (DBL_EPSILON). The fluid pitzDaily tutorial (kEqn LES) now matches OpenFOAM 13 (U was 35% off after one step).
- OpenFOAM 13 multicomponentMixture with rhoConst species: the mixture density is the harmonic mass-weighted mean, 1/sum(Y_i/rho_i) (v1912 mass-weighted). The multicomponentFluid lockExchange tutorial now matches OpenFOAM 13 (U was 1.3e-5 off after one step).
- OpenFOAM 13 cases: the wall functions of SpalartAllmaras, the LES models and the remaining Reynolds-stress path take OpenFOAM 13's nearWallDist (the wall cell's wave distance) instead of v1912's per-face distance, as kEpsilon and kOmegaSST already did. The incompressibleFluid motorBike tutorial (SpalartAllmaras, Spalding wall functions) matched to 0.26 in p after one iteration; it now matches to 2e-12.
- OpenFOAM 13 cases follow more of OpenFOAM 13's own rules, found by comparing the OpenFOAM 13 tutorials that ran but did not match:
  - backward time stepping is Euler only for a field's first time derivative of the run, so later outer iterations and the ddt flux correction of the first step are already backward (planarCouette);
  - steady buoyant `fluid` cases drive the velocity with the relaxed buoyancy-pressure force, start each pressure corrector from the thermophysical density, and keep the values that `p_rgh = p - rho gh - pRef` gave non-coupled `p_rgh` patches until the pressure solve (hotRoomBoussinesqSteady, iglooWithFridges);
  - steady `fluid` cases start the pressure corrector from the relaxed thermophysical density (angledDuctExplicitFixedCoeff);
  - epsilon and omega wall functions set their wall cells after the other fvConstraints, as OpenFOAM 13 does;
  - CHT fluid regions predict alphat at the start of each iteration, from the density after the continuity solve (coolingCylinder2D);
  - OpenFOAM 13 equation-of-state enthalpy forms (rhoConst, Boussinesq, incompressiblePerfectGas, perfectFluid);
  - alphat is predicted at the start of each iteration in reacting parcel `multicomponentFluid` cases.
- The LES `cubeRootVol` delta of axisymmetric (wedge) cases uses the 2-D form, since wedge patches remove the azimuthal direction from the mesh's solution directions, as in OpenFOAM (nozzleFlow2D).
- `wedge` patches no longer stop a run that advects a symmetric-tensor
  field with `linearUpwind` (the gradient of the stress on the wedge).
- OpenFOAM 13 `incompressibleVoF`: on the first time step of a run the
  momentum equation's old density is the density after the alpha
  predictor, as OpenFOAM 13 (it differed when the initial velocity was not
  zero).
- OpenFOAM 13 compressibleVoF runs with clouds and a film now restart from OpenFOAM 13's own written state as OpenFOAM 13 does: clouds read its barycentric `positions` and its injection and film-transfer counts, and write them in its format; `vDot` is read and written; film and VoF coupling conditions keep their written value until their first update.
- OpenFOAM 13 `incompressibleVoF`: the first time step's old density is taken once, at the first momentum equation, and kept by the later outer correctors (it was taken again at every outer corrector, which dropped `ddt(rho)` there and changed `waveForcing` cases with several outer correctors).
- OpenFOAM 13 cases: `incompressibleVoF` with local time stepping now uses OpenFOAM 13's reciprocal time step `surfaceSum(|phi|)/(2 maxCo V)` (and `minDeltaT`), and `nutkRoughWallFunction` follows OpenFOAM 13's limits (`yPlus >= e/E`, log-law clipped at 0, result within `[0.5 nut_old, max(2 nut_old, nu)]`). The static OpenFOAM 13 `DTCHull` tutorial now matches OpenFOAM 13 to 1e-11.
- OpenFOAM 13 `compressibleVoF`: the mixture viscosity is refreshed right
  after the phase fraction (`mixture.correct()`), so a film next to the
  region reads the current value; this was a 1.5% film velocity gap.
- OpenFOAM 13 VoF cases no longer shift p and p_rgh to the reference level at start-up: OpenFOAM 13 builds p = p_rgh + rho gh as read and sets the level in the first pressure corrector. The shift changed pressure-dependent sources (cavitation) in the first step of closed domains.
- OpenFOAM 13 `VoFCavitation`: the run's first step with several outer correctors no longer re-copies the old density each outer corrector.
- OpenFOAM 13 compressibleVoF regions of foamMultiRun cases now run decomposed (they were refused): the VoFFilmTransfer face cells are found with the right face numbering in decomposed runs, and film surface values that cross processors are exchanged at fixed points of the time step. Gate foundationVoFFilm adds 2- and 4-processor runs (on 4 the film and VoF regions are split differently).
- OpenFOAM 13 cases: `rhoConst`, `icoPolynomial`, `Boussinesq`, `incompressiblePerfectGas` and `perfectFluid` enthalpies now carry OpenFOAM 13's flow-work term, and `compressibleVoF` with two incompressible phases drops the phase-fraction divergence term, as OpenFOAM 13 does.
- OpenFOAM 13 WALE: the subgrid k denominator uses OpenFOAM 13's small
  (machine epsilon), so channel395 now matches OpenFOAM 13.
- The `wallHeatFlux` function object now stores its field from the start, so a later `sets` function object that samples `wallHeatFlux` finds it, as in OpenFOAM.
- OpenFOAM 13 multicomponentFluid cases with `hePsiThermo` use the fluid
  module's pressure corrector (they were far off with v1912 reactingFoam's),
  and `coefficientWilkeMulticomponentMixture` is supported
  (counterFlowFlame2D_GRI_TDAC now matches OpenFOAM 13).
- v2412 overset runs whose meshes are each other's donors (rigidBodyHull's hull and propeller): `gh` gets one acceptor pass after a mesh update (not two), and `bound()` interpolates `max(psi, psiMin)` and its average at the acceptors as v2412 does. The written `p` and the bounded epsilon now match v2412 there. v2412 overInterDyMFoam's `density` entry in turbulenceProperties, which v2412 never reads, no longer stops `-strict` runs.
- Decomposed OpenFOAM v2412 overset runs now match the serial run. They no longer build a start-up stencil, which v2412 doesn't do. They find the overset patches by name, because face numbers shift on a processor mesh. They interpolate the old-time values at the acceptors, and they apply the hole-cell value rule after each overset solve.
- OpenFOAM v2412 overset: `rhoUf` in overRhoPimpleDyMFoam and overBuoyantPimpleDyMFoam (movingBox was 5e-5 off) and the written `p` of overInterDyMFoam (1e-3 off at the acceptors) now follow v2412's acceptor interpolation. The `oversetV2412` gate also compares `p` and `rhoUf`.
- Overset (OpenFOAM v2412): the overset patch's `setHoleCellValue`/`holeCellValue`; the `magSqr` field that `limitedLinear` limits vector fields on is interpolated at the acceptors, as v2412 does for every field function result; `overPimpleDyMFoam` and `overBuoyantPimpleDyMFoam` no longer interpolate the reconstructed pressure term twice; and the first step's old cell mask and old velocity are the updated ones, as v2412's lazily created old times are. The v2412 `rotatingSquare` tutorial now matches v2412 (it differed by 5%), and it is a new case of the overset v2412 gate.
- v2412 overInterDyMFoam: symmetry, wedge and other transform conditions on U now evaluate themselves when HbyA is assigned, as v2412 does, so they carry no normal flux into the pressure equation (rigidBodyHull p_rgh gap 3e-4 down to v2412's own round-off).
- `vela reconstructPar -latestTime` (and `-time`) on OpenFOAM 13 cases drops
  `0/` unless `-withZero`, as OpenFOAM 13 does, and `extrapolatedCalculated`
  patches are evaluated on read by the field-rewriting utilities.
- `vela decomposePar` and `vela reconstructPar` on OpenFOAM 13 cases write fields with at least 10 significant digits, as OpenFOAM 13 does after writing the meshes (it raises the default precision then); `decomposePar -fields`, which writes no mesh, keeps writePrecision.
- `vela reconstructPar` on OpenFOAM 13 cases takes surface field values from both sides of processor faces (fluxes from the neighbour side negated, later processors last), writes surface field values on patches without faces, writes `prghEntrainmentPressure`'s trailing `rho`, and writes binary list entries in OpenFOAM 13's long form.
- Decomposed runs: the 2-D solution directions now come from the empty faces of the whole mesh, so a processor without empty faces no longer solves an extra vector component (it deadlocked the run), and flowRateOutletVelocity on a processor without faces of its patch no longer evaluates at start-up when the file has a value (it hung the run in the patch's flow-rate sum).
- `solver PBiCG` runs preconditioned bi-conjugate gradients, as OpenFOAM's PBiCG, instead of PBiCGStab (still PBiCGStab across cyclic or processor interfaces). PBiCGStab broke down to NaN on a species equation whose source sits in one cell (DLR_A_LTS's HO2) where PBiCG converges in 6 iterations.
- cyclicPeriodicAMI in cases written by OpenFOAM v2412: the periodic AMI weights are no longer normalised (v2412 builds it with requireMatch false, so a face's weights add up to its covered fraction, while the matrix diagonal still takes the face's whole coefficient), and with a rotational periodic patch vectors and the neighbour deltas cross the interface in cylindrical coordinates about its axis, as in v2412's cyclicAMIPolyPatch::interpolate. The periodic patch may also be a cyclicAMI. The v2412 axialTurbine_rotating_oneBlade tutorial now matches v2412 (2.4e-2 before, 3.5e-11 now). New gate periodicAmi2412.
- `Gauss pointLinear` gradients used each face's own interpolation weight for the fan point; OpenFOAM uses the weight of the face numbered like the owner cell, so skewed or graded meshes differed by a few percent.
- `polyHexcoreMesh`: long analytic cylinders are sampled only where they reach the domain (relativeMotion ran out of memory), and a zone surface inside another no longer leaves the inner zone empty.
- `polyHexcoreMesh`: faces on the domain box's sides that lie on a surface (inlets given on the block's sides, as in snappyHexMesh cases), or that snapping moved onto one, take that surface's patch; box-side patches left without faces are dropped; surface `patchInfo inGroups` are written to the boundary file.
- `polyHexcoreMesh`: surfaces on the domain box's low sides (inlets on the block's side) no longer stop just short of the side (membrane's inlets lost 14-21% of their area); a zone sheet ending on a wall no longer opens a gap where the wall's points snapped onto it.
- `vela polyHexcoreMesh`: a lattice point snapped onto the surface beside a sharp corner now moves onto the corner instead of the mean of its crossings, so walls next to box and building edges no longer lean across the corner (by up to 14 degrees where a roof lies on a cube plane).
- `vela polyHexcoreMesh` meshes dirty CAD: closed bodies with holes no longer vanish (holes whose rim continues the surface are closed with a fan, as in sphere_gapClosure and motorBike_leakDetection; duct ends, and loops on the ground or another surface, stay open), surfaces are repaired on reading (corners within 1e-6 of the surface size merged, collapsed triangles dropped, T-junction edges split), and a sheet joined to a body along a shared edge (cpuCabinet's fan shroud) is meshed as a baffle instead of being lost.
- `vela polyHexcoreMesh`'s thin-part check tests samples less than a quarter cube apart on one triangle once (fsi-bridge1's long sliver triangles took 250 s, now 13 s; results unchanged).
- `vela polyHexcoreMesh` also merges cells across skewed internal faces (a thin prism-layer cell beside a cut cell, with the cell above it): adjoint motorBike 10 skewed faces to 4.
- `vela polyHexcoreMesh` leaves the domain side's faces round the foot of a closed body standing on it (a car's floor on the ground, fridges in the igloo) on the side's patch, as snappyHexMesh does, instead of giving them the body's patch; patches left without faces are removed, so a tutorial's `0/` files need no entry for them.
- `vela polyHexcoreMesh` names `searchableSurfaceCollection` regions as OpenFOAM does (`twoFridgeFreezers_seal_0` with `mergeSubRegions true`), so a snappyHexMesh case's `0/` entries apply; before, iglooWithFridges' fridges were never heated.
- `vela polyHexcoreMesh` grows wall layers on boxes (their sides are now triangulated to the cell size) and keeps a pipe's wall beside the inlet disc that closes it on the wall's patch (injectorPipe's air inlet was 82% too large); ground faces that layers lift a little no longer take a nearby wall's patch, and a layers entry that matches no patch no longer switches off sharp edges.
- `polyHexcoreMesh` layers grown from the surface: a patch with a few double-sided triangles keeps layers on the rest (windAroundBuildings lost them on every building over 33 such triangles), and triangles more than two cubes across are split before the offset, so box-like parts given as a few big triangles get layers on their faces (windAroundBuildings 0.3% → 73% of the wall). The room check in front of the surface is about 2x faster on finely triangulated parts.
- `polyHexcoreMesh`: closed parts pushed into each other (a fan's blades sunk into its hub) no longer leave fluid cells inside the overlap: crossings of closed parts count in and out instead of flipping inside/outside. The patch-area check leaves out surface inside another closed part, so the fan no longer warns that its blades are 15% short.
- `polyHexcoreMesh`: an open zone surface ending on walls (membrane) no longer leaks between its two sides, and a closed zone's faces are exactly the surface's (no slivers off it on cube planes).
- `polyHexcoreMesh`: zone faces the cut leaves just off the zone surface where it meets a wall now join the zone, so the zone's two sides no longer meet there (propeller). Skewed faces on the domain box's sides (a baffle ending there) join a neighbouring face of their own patch (opposite_walls now passes checkMesh).
- `polyHexcoreMesh`: a closed zone surface (an AMI cylinder) keeps its rims: no tiny faces off the surface there, so rotatingFanInRoom runs without `lowWeightCorrection`; cubes whose only sheet points were snapped onto the sheet are now split along it (a rotating zone leaked through them on finer meshes).
- `polyHexcoreMesh`: walls next to the end of a zone surface (annularThermalMixer's rotating tube on its inlet and outlet discs) take the solid surface's patch, not the zone's, so the zone's faces all pair up.
- `polyHexcoreMesh`: an open surface whose free edges end inside the fluid (a plate, a pipe end inside another pipe) is meshed as a baffle with fluid on both sides, as snappyHexMesh does; before, only part of one side was meshed (opposite_walls' plates came out at 50-60% of their area).
- `polyHexcoreMesh`: the patch-area warning leaves out surface parts on the domain's sides, which nothing wets.
- `vela reconstructPar` on an OpenFOAM 13 case with no time to reconstruct selects `constant` with OpenFOAM 13's warning, as OpenFOAM 13 does, instead of stopping with "No times selected".
- The Windows release check now also runs in a `windows_only` run, which it skipped before because the other release jobs are skipped there.
- Release workflow: the Windows job installs the Linux package's runtime libraries (Open MPI, Scotch) before comparing the cavity against it, and `windows_only` dispatches build and attach just the Windows zip to an existing release (0.8.0's zip was attached this way).
- A v2412 or OpenFOAM 13 run that restarts from a time directory named with more digits than `timePrecision` (such as `1.361537399996853` at precision 6) now raises the precision the way OpenFOAM does, so the time directories it writes get the same names as OpenFOAM's. Before, VelaCFD wrote `1.366537`, where v2412 writes `1.3665373999968529`. v1912 cases keep their precision, as v1912 does.
- VoF solvers keep the momentum transport's mixture viscosity current after
  every alpha solve, so the viscous force on a moving body between outer
  correctors matches OpenFOAM (gate `of13FloatingBody`).
- The surfaceSplitByTopology baffles gate no longer fails when OpenFOAM and VelaCFD write their VTK files in different seconds: the write time in the legacy VTK header is masked, and everything else is still compared byte for byte.
- `vela setFields` no longer writes a field's `#include`d top-level entries back into the field file (OpenFOAM writes only dimensions, internalField and boundaryField).
- `sets` (sampleLines) writes no `postProcessing/<name>/<time>` directory when none of its fields exist, as OpenFOAM (a kOmegaSST field list in a kEpsilon setup).
- `vela snappyHexMesh`: layer addition with a `displacementMotionSolver` shrinker no longer stops on "sequential PCG: preconditioner GAMG" under the default `solverSelection auto`; the shrinker keeps the preconditioner its dictionary names (iglooWithFridges with layers).
- OpenFOAM v2412 `sixDoFRigidBodyDisplacement` takes `g` from `constant/g` when the condition gives none, and the v2412 compressibleInterFoam energy equation drops the `- contErr/rho*p` term. The v2412 `compressibleInterDyMFoam` sphereDrop tutorial now matches v2412 (it was 26% off in U after three steps). New gate `sphereDropV2412`.
- Incompressible solvers on a static mesh read the mesh points of the start
  time (`<time>/polyMesh/points`) as OpenFOAM does, instead of the original
  points.
- `-strict` no longer stops on the entries of a `$name;`-only solver dictionary (such as `pcorr` merged into `pcorrFinal` with `correctPhi` off) after the solver re-reads `system/fvSolution`.
- `vela surfaceFeatureExtract` prints the controlDict switch overrides, the
  `plane` subset and `baffles` lines, the trim lines before the subset lines
  and the bounding box at the write precision, as OpenFOAM does.
- `vela surfaceFeatureExtract` classifies a geometric feature edge flatter than the flat tolerance as flat (only reachable with an included angle near 180 degrees), as OpenFOAM does.
- `vela surfaceFeatureExtract` now handles `subsetFeatures { nonManifoldEdges no; }` on surfaces with edges of more than two faces (OpenFOAM's flat-region test, ESI dialects), orders edge faces like OpenFOAM, and prints the `writeObj` component lines and the execution time. The motorBike tutorial now matches v1912 and v2412.
- The `surfaces` function object reads a surface's own `surfaceFormat` (and its `formatOptions`, merged with the function object's; v2412 `default` options too) and `invariant true`: such a surface keeps the geometry of the write it was first cut at when the mesh moves, and a patch surface with `interpolate true` then samples its points where they were, on the moved faces, as OpenFOAM does.
- Thermal shells read `constant/faOptions` when the case has one, before `system/faOptions`, as OpenFOAM v2412 does. Before, a `constant/faOptions` was skipped without a word.
- `vela topoSet` prints OpenFOAM's whole log (Create time, Create polyMesh,
  Reading the dictionary, End), names the start time when the case has no
  time directory, prints the regionToCell/regionsToCell region lines in
  v1912 too, and orders setsToFaceZone orientation warnings as OpenFOAM
  does. Meshes with cyclicACMI patches are refused in v2412 (its mesh read
  logs the ACMI coverage).
- `vela topoSet` synchronises face and point sets across cyclic patches, lets plain cell and point sources act on cell/point zone sets, finds regionToCell points with OpenFOAM's cell-tree search, prints log numbers at the controlDict writePrecision, gzips sets with writeCompression on, and matches v2412's regionsToCell and missing-patch messages.
- `turbulenceFields` `nut` with a laminar model no longer crashes: it writes OpenFOAM's zero, calculated field.
- twoPhaseEulerFoam writes each turbulent phase's `alphat.<phase>` as OpenFOAM does (rho nut/Prt, with the wall functions' own Prt); the energy equation still uses mut.
- `uniformFixedValue` keeps the `value` written in the field file until the first time step, as OpenFOAM v1912 and v2412 do, instead of evaluating its function at the start (OpenFOAM 13 still evaluates it). This matters where the two differ: v2412's windshieldCondensation (inlet temperature) now matches v2412 (its cabin's nut was 41% off).
- Utilities on OpenFOAM 13 cases no longer read non-conformal couples as cyclicAMI pairs (which they then wrote back as cyclicAMI patch fields); only the solvers do.
- v2412 cyclicAMI weights now start the advancing-front walk at source face 0 and target face 0 without a search, as OpenFOAM v2412 does. On AMI patches whose target side is in pieces that share no edge this changes the weights; the denseRotor2DAMI weight sums now match v2412 (gate `ami2412Start`).
- OpenFOAM v2412 combined-wall near-wall distance now honours `OptimisationSwitches { useCombinedWallPatch 0; }` in the case controlDict.
- compressibleInterFoam on OpenFOAM v2412 cases drops `- contErr/rho*p` from the temperature equation's pressure work, as v2412 does (was v1912's form: 0.3% temperature error at the interface from the second step of waterCooler).
- Coupled region walls with `thicknessLayers` in cases written by OpenFOAM v2412 take v2412's form: the layers in series with the neighbour's conductance and the neighbour's cell temperature as reference (externalCoupledHeater now matches v2412).
- Decomposed v2412 cases with kEpsilon-family models and epsilon wall functions now match v2412. v2412 refreshes epsilon's processor-boundary values after the wall functions set the wall cells, and v1912 keeps the old ones until the solve. VelaCFD applied v1912's rule to both. This was 1e-4 off on the lumpedPointMotion bridge. New gate `v2412CoupledEpsilon`.
- `externalCoupledTemperature` reads `htcRefTemperature user`'s `Tref` as a Function1 of the time, as OpenFOAM v2412 does (the v2412 `externalCoupledSquareBendLiq` tutorial switches it with an expression); a plain number reads as before. The `externalCoupled` function object writes the case's `statusDone` to the lock file at the end.
- Function objects accept writeFile's inherited `writePrecision` and `useUserTime` entries even when they write no file of their own (v2412 twoPhaseEulerFoam RAS bubbleColumn's regionSizeDistribution ran only without `-strict`).
- Sampled surfaces (`sampledTriSurfaceMesh`, `distanceSurface`) read `constant/triSurface/<name>.gz` when the plain file is missing, as OpenFOAM does (v2412 squareBend stopped at its first write).
- `turbulenceFields` with Spalart-Allmaras models writes `k`, `epsilon` and the fields made from them instead of skipping them: v2412's estimates of `k`, `epsilon`, `omega` in v2412 cases, zero `k` and `epsilon` as v1912 otherwise, and `mag`/`magSqr` accept the `R` and `devReff` tensors it makes (v2412 airFoil2D stopped at its first write).
- Function-object tables honour the function object's own `writePrecision`.
- OpenFOAM v2412 cases: the scalarTransport function object now writes its field after it solves, as v2412 does (v1912 writes it before), so windshieldCondensation's H2O matches v2412 instead of lagging one step. Function objects of a region in a multi-region case now write their fields into `<time>/<region>/`, and `fixedGradient` conditions write the gradient a solver or coupled wall set. A controlDict whose banner reads `Version: 2412` (as v2412's own utilities rewrite it) now selects v2412's rules too.
- `hConst`/`eConst` thermo in cases written by OpenFOAM v2412 take `Tref = Tstd` by default, as v2412: the energy level enters the residual normalisation, so solver iteration counts now match.
- OpenFOAM v2412 `injectedParticleInjection` and `injectedParticleDistributionInjection`
  take a particle's volume as pi/6 d^3, as v2412 does (v1912 cases keep pi/16), so the
  injected mass and parcel masses of the v2412 vofToLagrangian tutorials match.
- An injectedParticle cloud in the `positions` form whose cells are -1 (as
  extractEulerianParticles writes it) is now located by searching the mesh instead of
  being refused.
- In OpenFOAM v2412 cases, an `inletOutlet` or `outletInlet` patch with no `value` entry starts from the cell values, as v2412 does; v1912 cases keep v1912's start from `inletValue`/`outletValue` (v2412 simpleReactingParcelFoam verticalChannel was 2.6e-3 off in H2O after one step).
- In v2412 mode, `inletOutlet` and `outletInlet` without a `value` entry start from the cell values, as v2412 does (v1912 starts from `inletValue`). The gas phase of simpleReactingParcelFoam/verticalChannel now matches v2412.
- Cases written by OpenFOAM v2412 no longer stop under `-strict` on the `source` entry that v2412's mixed conditions write and never read (thermalBaffle1D after createBaffles: buoyantSimpleFoam circuitBoardCooling).
- The momentum function object reads OpenFOAM v2412's `useNamePrefix` (it only renames fields that neither OpenFOAM nor Vela writes), so `-strict` no longer refuses the kivaTest, pipeCyclic and pisoFoam cavity tutorials over it.
- OpenFOAM v2412 moving-mesh tutorials: the `inverseDistance` motion diffusivity takes the wall-distance wave's face values on the listed patches only (the other patches take their cell's distance, as v2412), so `potentialFreeSurfaceDyMFoam/oscillatingBox` matches v2412; `rigidBodyMotion` reads `accelerationRelaxation` as a function of time in v2412 cases (`interFoam/RAS/floatingObject` matches v2412).
- The first written `epsilon_0`/`omega_0` of a run holds the wall-function cell values, as OpenFOAM (which creates the old level at its first use in the step).
- `surfaceFieldValue` accepts `writeTotalArea`, an old keyword no current OpenFOAM reads.
- DPMFoam and MPPICFoam run on a static mesh and ignore a `constant/dynamicMeshDict`, as OpenFOAM does (v2412's MPPICDyMFoam/column tutorial runs MPPICFoam with one), instead of refusing the case. In v2412 mode MPPIC parcels keep and write their last velocity correction `UCorrect`, as v2412 does. MPPICDyMFoam/column now matches v2412.
- OpenFOAM v2412 cases now locate injected parcels the way v2412 does (tracking from the exact cell centre through each tet of the cell) and use v2412's tet-face hit test, so parcels no longer take a near-zero first step that resets their heat capacity; coalChemistryFoam simplifiedSiwek now matches v2412.
- icoReactingMultiphaseInterFoam no longer evaluates T's boundary a second
  time after the energy solve, which OpenFOAM does not do: a wall condition
  that reads the wall temperatures (a coded `h`) saw the solved values a
  step early.
- Multi-region cases now run function objects given a `region` on that region instead of skipping them with a notice: any function object in a fluid region, and probes, volFieldValue, fieldMinMax and fieldExtents in a solid region (Function objects in two-phase Euler and film regions, and other types in solid regions, are still reported as ignored.) They write where OpenFOAM does: probes under `postProcessing/<name>/<region>/`, other tables under `postProcessing/<region>/<name>/`, with the region's name in the volFieldValue header. In OpenFOAM v2412 cases, probe tables use v2412's left-aligned columns and single `# Time` header line, and the probe file of a field that appears after the start (such as a scalarTransport field) still goes in the start-time folder.
- compressibleInterDyMFoam (v1912 and v2412 forms) on a mesh whose topology changes (layerAdditionRemoval): the rebuilt solver now continues the run as OpenFOAM does. divU0, divUp, dgdt and the phases' densities are carried over as mapped instead of being formed again on the new mesh, and the first step after the change no longer uses the forms of a run's first step. v2412 sphereDrop after its first added layer went from 4.8e-4 to 1e-6 in U; the sphereDropV2412 gate has a new case that adds three layers in four steps.
- OpenFOAM v2412 cases with wall boiling (`alphatWallBoilingWallFunction` in
  reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam and
  chtMultiRegionTwoPhaseEulerFoam) now follow v2412's rules: the latent heat
  from the liquid enthalpy at saturation, the cell temperature as the liquid
  temperature, film-boiling properties at the wall saturation temperature,
  Jeschar's minimum heat flux without the 0.09 factor (Kmhf default 0.16), and
  the vapour's alphat. The reacting two-phase and multiphase systems clamp the phase
  fractions to [1e-15, 1 - 1e-15], and the wall normal of the cells on a wall comes from
  the face that v2412's wall-distance correction picks. solidQuenching2D now
  agrees with v2412 to ~5e-8 over 20 steps (it was off by 0.3); wallBoiling1D and the
  reactingMultiphaseEulerFoam wallBoiling1D_2phase/_3phase cases to ~1e-11.
- In cases with an OpenFOAM v2412 banner the meshWave wall distance of non-wall patches is now the cell's, as v2412: kOmegaSST's nut on inlets and outlets was off by up to 1e-5 (wingMotion2D_simpleFoam now matches v2412 to 9e-10).
- In OpenFOAM v2412 cases, the meshWave wall distance on inlet, outlet and other non-wall, non-coupled patches now takes the cells' distance (v2412's `y.correctBoundaryConditions()`), as kOmegaSST's F2 and the inlet nut beside a wall read it. v1912 cases keep the face distance. Before, kOmegaSST channels with wall functions were 1e-3 off in U after one step in v2412 cases.
- In OpenFOAM v2412 cases the meshWave wall distance on patches that are not walls is now the next cell's distance, as in v2412 (k-omega SST's blending near inlets and outlets that touch walls), and `epsilonWallFunction` and `omegaWallFunction` use their own `Cmu`, `kappa` and `E`.
- Nut wall functions with non-default `Cmu`, `kappa` or `E` are accepted when every wall patch uses the same set (they were refused).
- `vela -postProcess` on a case with `atmBoundaryLayer` conditions no longer stops for want of the mesh.
- Cases written by OpenFOAM v2412 give non-wall patches (inlets, outlets) the wall distance of their cells, as v2412: kOmegaSST's `nut` on such patches now matches v2412 (it was 0.1% off on airRecirculationRoom's inlet).
- `vela surfaceWrap`: thin rods (not only sheets) are kept `minThickness` thick, folds where the wrap pinched together are smoothed, flat and sliver triangles get their edges flipped, very short edges collapse more readily, and parts of the wrap that nearly touch are moved apart. Without these, tetrahedral meshes of wrapped CAD such as the motorBike got millimetre-sized cells or never fitted the surface.
- `vela delaunayMesh` and `vela polyHexcoreMesh`: cells closed in on all sides by walls are dropped (they made the pressure equation singular and the solve NaN). `delaunayMesh` reads `controlDict` before meshing, not after, and keeps fitting tetrahedra to the surfaces while that makes progress (up to 120 rounds) instead of stopping at 40.

### Performance

- chtMultiRegionFoam with `useImplicit` coupled walls (v2412) assembles the regions' combined energy matrix on the device, with no copies to and from the host each solve (about 35 MB per solve before on a 180k-cell heater case). Results are unchanged.
- Decomposed multi-region runs gather a coupled wall's neighbour values (temperature, conductance and, where used, radiative flux and thermal inertia) in one copy and one collective per update instead of one each.
- Removing finished parcels (evaporated, escaped, stuck) now compacts the
  cloud on the device instead of copying every parcel array to the host and
  back each step. On the aachenBomb spray gate this cuts per-step copies from
  about 2 MB to 0.3 MB, with identical results.
- CPU builds: GAMG's block-local Gauss-Seidel on the coarse levels visits each cell once per sweep (cells grouped by block and colour once per level) instead of scanning the block once per colour. Same arithmetic, identical results; one-core pimpleFoam pitzDaily (49k cells) 11.3 s to 9.8 s for 30 steps.
- CPU builds: `solverSelection auto` no longer switches GAMG pressure solves to GAMG-preconditioned CG; plain GAMG was as fast or faster on every case measured (up to 1.7x). GPU builds are unchanged.
- `vela delaunayMesh` is about twice as fast: the sliver passes stop once a pass finds under a tenth of the first pass's points (the flips handle the rest, with the same checkMesh quality), and the new tetrahedra of each inserted point are paired by a hash table instead of a sort (same meshes). Box and sphere at 1.95M tetrahedra: 98 s to 49 s; the messy-CAD example: 160 s to 73 s.
- `vela delaunayMesh` fits the tetrahedra to the surfaces in fewer rounds: missing surface triangles are handled in the same round as missing edges instead of waiting for every edge first. The wrapped motorBike (3.48M tetrahedra) takes 9 rounds instead of 26 and meshes in 171 s instead of 385 s, with the same quality.
- `turbulentDFSEMInlet` sums the eddies at its inlet faces on the GPU instead of in a single host thread, which took faces times eddies operations every step (3772 x 601 on channel395DFSEM). The kernel is compiled without fused multiply-adds, so results are unchanged.
- The `vanDriest` LES filter width copies only the wall faces and their cells to the host each step, not the whole velocity field (1.25 MB to 0.09 MB per step on a 38k-cell channel). Its wall-distance wave still runs on the host.
- Finite-area solves build their matrix addressing once per area mesh instead of on every solve (results identical).
- OpenFOAM 13 isothermal film: the contact-angle force runs on the device and the boundary masks of the pressure and flux terms are built once, so a film step no longer copies fields between host and device (rivuletPanel, 43k cells: 12.5 MB to 3 KB per step; results identical).
- GAMG `DIC`/`DICGaussSeidel` smoothing on CPU builds sweeps each block from compact in-block neighbour lists instead of scanning every row twice: identical results, pimpleFoam pitzDaily (49k cells, one core) pressure solve about 20% faster.
- Fewer copies between the GPU and the host each time step in multi-region and film heat-transfer cases. Results are unchanged, bit for bit.
  - OpenFOAM 13 `interRegionPorosityForce` runs on the device. A constant `interRegionHeatTransfer` coefficient is mapped to the neighbour region only once. The OpenFOAM 13 heatExchanger tutorial now copies nothing per step, down from about 15 MB.
  - The v2412 surface film (reactingParcelFoam) computes its heat transfer coefficient, primary-region sources, wall mass transfer, surface velocity and Courant number on the device. The cloud reads only the film faces' wall velocity. The hotBoxes tutorial went from about 40 MB to 2 MB per step.
  - The `directionalPressureGradient` fvOption and the `filmFlux` function object gather only their own cells and faces.
- Less memory per cell, with identical results: GAMG solvers and
  preconditioners with the same settings on one matrix structure (`p_rgh`,
  `p_rghFinal`, `pcorr`) share one hierarchy, DIC-only GAMG levels keep no
  colour-ordered coefficient copy, a static mesh keeps no GAMG
  re-agglomeration records, and the OpenFOAM 13 wave models use the mesh's
  geometry instead of a copy. A 353k-cell wave3D case peaks at 1.13 GB
  instead of 1.44 GB.
- Moving meshes with a turbulence model: after each mesh move only the centres of the wall cells come back from the device for the wall distances (the whole mesh geometry did), and the mesh flux is no longer copied to the host, where nothing read it. OpenFOAM 13 floatingObject: 1.9 -> 0.4 MB copied to the host per step, results identical.
- OpenFOAM 13 dense-particle clouds (MPPIC damping and packing) take their
  predictor step and injection on the device, and the cloud's volume
  fraction, void fraction and flux fields are built there from per-cell
  parcel lists. injectionChannel copies 0.53 MB to the device and 0.36 MB
  back per step instead of 7.6 MB and 4.6 MB; results are unchanged.
- OpenFOAM 13 XiFluid copies only the ignition-source cells to the host
  each step. Results are unchanged.
- OpenFOAM 13 multi-region cases with moving regions (notchedRoller) no longer read a static solid region's mesh from disk again at every step, and remapping a field across the re-stitched couples copies only the patch's values: about 40% less time per step on notchedRoller. Results are unchanged.
- OpenFOAM 13 wave cases: the wave boundary conditions and `waveForcing` evaluate the wave formulas once per time step (and again only after a mesh move), `waveForcing` only at the cells it forces, on all host threads, with the wave constants computed once. `floatingObjectWaves` runs about 3.7x faster on the CPU build and copies less to the host; results are unchanged.
- CPU runs that start while the machine's cores are already busy (another Vela run, or other programs) now restart once with brief OpenMP spinning instead of the runtime's long spin-wait. Two 4-thread pitzDaily runs side by side on 4 cores: 270 s before, 2.5 to 2.9 s now. Runs on an idle machine are unchanged, results are identical, and any `OMP_WAIT_POLICY`, `GOMP_SPINCOUNT` or `KMP_BLOCKTIME` setting wins (`VELA_OMP_WAIT=spin` turns the check off).
- Moving meshes without couplings and overset meshes keep their face addressing and the GAMG face-area weights on the device between moves: overset simpleRotor (v2412) copies 13% less per step, results identical.
- Overset cellVolumeWeight stencil: each cell-pair overlap is computed once for both the seed test and the volume, and the zone pairs are mapped on separate host threads (about half the stencil time on two-rotor cases; same stencil).
- Overset (OpenFOAM v2412 rules): the hole-cell value copy after each overset solve and the fringe mass-flux balance now run on the device, without copying fields to the host every solve.
- `vela polyHexcoreMesh` needs about 40% less memory: its surface search grid keeps only the bins a surface touches (motorBike, 719k cells: 1.9 GB to 1.2 GB peak). Meshes are unchanged. `VELA_PHC_TIMING=1` now also prints resident memory per cut-cell stage.
- `polyHexcoreMesh` runs its per-cube searches (refinement marking, cube cut test, edge crossings, cube pieces) on all cores and frees its lattice tables once the faces are built: the LES motorBike (3.6M cells) went from 178 s and 5.5 GB peak to about 150 s and 4.9 GB on 4 cores. The meshes are byte for byte the same.
- `polyHexcoreMesh`: the check for surface inside other closed parts skips triangles outside every other closed part's bounding box (windAroundBuildings, 400k triangles in many parts: 51 s -> 14 s to mesh, same mesh).
- `polyHexcoreMesh`: the sheet-edge and sharp-edge steps of the cut skip faces with no sheet crossing and look up nearby surface triangles once per cube, point numbers of uncut cubes are looked up in parallel, and the overlapping-parts table no longer stores fluid points. The 3.6M-cell LES motorBike meshes in about 195 s instead of 250-300 s; meshes are unchanged.
- `polyHexcoreMesh` uses more threads. Layer checks, the skewed-face merge, the fluid flood and the wall-patch lookups now run in parallel. The 2.2M-cell motorBike meshes in 87 s on 4 threads instead of 118 s, and the mesh is byte-identical at any thread count.
- `vela selectCells` (and the new snappyRefineMesh) test surface edges only against the mesh faces near them, and the cell cutter builds OpenFOAM's edge numbering without hash sets.
- OpenFOAM 13 VoFFilmTransfer: the transfer test and rates between a compressibleVoF region and its film stay on the device, copying only the film patch's values: VoFToFilm 2.77 to 0.08 MB per step, cylinderVoF 4.5 to 1.3 MB, results identical.

### Known issues

- The VOF solvers (interFoam and its family: interIsoFoam, multiphaseInterFoam, interPhaseChangeFoam, compressibleInterFoam, driftFluxFoam, twoLiquidMixingFoam, interMixingFoam, icoReactingMultiphaseInterFoam) ignore the v2412 laminar model `generalizedNewtonian`: their momentum equation uses the plain mixture viscosity, so velocities are wrong without a warning. The incompressible and compressible single-phase solvers are not affected. Fixed after 0.9.0 (the VOF solvers use the model's viscosity, and solvers that would ignore it refuse it).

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

[Unreleased]: https://github.com/OmarZaki96/VelaCFD/compare/v0.12.1...HEAD
[0.12.1]: https://github.com/OmarZaki96/VelaCFD/compare/v0.12.0...v0.12.1
[0.12.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/OmarZaki96/VelaCFD/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/OmarZaki96/VelaCFD/releases/tag/v0.1.0
