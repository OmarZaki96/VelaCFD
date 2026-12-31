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
>
> **0.12.1:** the CPU `.deb` gives the same cavity fields as a source build,
> the Windows zip runs the cavity on Windows with the same fields as Linux,
> and the CUDA `.deb` installs with the right version and checksum. The
> 0.12.1 CUDA package has not been run on a GPU yet (no GPU was available
> when it was released).
> Please report problems on the
> [issue tracker](https://github.com/OmarZaki96/VelaCFD/issues).

## Known issues in 0.12.1

These were found after the 0.12.1 fixes were closed. Each gives a wrong
result without a warning, unless it says it stops. None of them is new in
0.12.x: earlier releases have them too. The fixes are written, checked
against OpenFOAM and held for 0.13.

**Most likely to matter**

- Cases from OpenFOAM versions between the ones VelaCFD follows run with a
  neighbour's rules and no notice: OpenFOAM 11 and 12 use OpenFOAM 13's,
  v2306 to v2406 use v2412's, and v2006 to v2212 (and cases with no version
  banner) use v1912's. v2006 to v2212 cases can be far off where those
  releases already follow v2412 (the scalarTransport function object, 100%;
  rhoPimpleFoam angledDuct, k 12x). Workaround for v2006 to v2212:
  `VELA_OPENFOAM_DIALECT=v2412`.
- OpenFOAM 13/14 `coneInjection` in a steady or local-time-step cloud
  injects no parcels (coal flame H2O up to 8% off).
- An OpenFOAM 14 case that still has only OpenFOAM 13's
  `combustionProperties` reacts in VelaCFD but not in OpenFOAM 14 (H2O up to
  20% off).
- `matchedFlowRateOutletVelocity` without a `value` entry starts from the
  wrong flow (pressure up to 50% off in the first step). OpenFOAM 13/14
  `swirlInletVelocity` without `value` starts from zero velocity, and
  OpenFOAM 14 `pressureInletOutletVelocity` without `value` from the full
  cell velocity. Workaround: give these patches a `value` entry.
- MRF zones on a moving or refining mesh in OpenFOAM 13/14
  incompressibleFluid, fluid and incompressibleVoF: the mesh-motion flux
  correction leaves MRF out (U 10-70% off). OpenFOAM 13/14
  incompressibleFluid refinement splitting cyclic faces with MRF: 22%.
- v2412 and v2606 fires over a pyrolysis panel: the panel's fuel gas does
  not enter the flame.
- OpenFOAM 13/14 probes and sample points that lie just past a cell face
  (under 1e-12 m), and line sets within about 1e-9 of a face, can read the
  neighbouring cell (up to 21% in U). Workaround: move the point off the face,
  or use `cellPoint`.
- OpenFOAM 13/14 `totalPressureIncompressible`/`Compressible` (or `pressure`
  with `calcTotal yes`) writes the static pressure. OpenFOAM 14 `flowType`
  uses OpenFOAM 13's formula. OpenFOAM 13/14 `ddt(p)` is zero at its first
  write.

**Restarts** (a run continued from a written time differs from an
uninterrupted one)

- Multi-region cases with `backward` in fluid regions ignore `<field>_0` on
  the first step (OpenFOAM 13 coolingCylinder2D U 14%). OpenFOAM 13/14
  decomposed backward restarts take an Euler first step.
- Compressible and buoyant `backward` restarts: a second restart ignores
  `T_0` (p 14% off in a flame); rhoReactingFoam and rhoReactingBuoyantFoam
  ignore `<specie>_0`; rhoPimpleFoam Crank-Nicolson on a moving mesh does not
  read its pcorr state (2e-6).
- OpenFOAM 13/14 fluid cases with mesh motion or the refiner and `dpdt`:
  the restart starts from the written dp/dt, OpenFOAM from zero. Workaround:
  delete `dpdt` from the restart time.
- OpenFOAM 13/14 refiner or meshToMesh changer: after a mesh change the
  written `beginTime` is the change time, so a restart writes at shifted
  times. Workaround: set `beginTime` to the run's start time.
- OpenFOAM 13/14 VoF restarted on a moving mesh with moving walls
  (floatingObject, 1e-6); v2412 overset restarts with turbulence (2.5e-4) or
  a floating body (1e-5); OpenFOAM 13/14 restarts from a time with moved
  points build `zonesGenerator` zones on the original points (kivaTest phi
  5e-2).
- Cloud restarts in v1912/v2412/v2606 cases take an injection's
  `volumeTotal` from the saved properties (1e-6, or the full ratio if the
  injection was edited). OpenFOAM 13/14 cloud mass totals and wall Qdot are
  wrong after a restart.
- Restarts from written results recompute `fixedFluxPressure` boundary
  values from the written gradient (1e-7 at 6-digit precision); contact-angle
  walls with the `limit` gradient near a meniscus (1e-5 alpha).
- Restarts of wall fires with coupled wall temperatures (wrong first-step
  gradients), v1912 P1 with `qr` walls (G up to 38%), solarLoad (qr starts at
  zero), and OpenFOAM 13/14 fires restarted from a time with `p_rgh` but no
  `0/p_rgh` (run without buoyancy; keep `0/p_rgh`).
- v2412 icoReactingMultiphaseInterFoam with file species boundary values
  that differ from the evaluated ones (1.5e-2 vapour fraction).
- Running a case again from the same start time leaves the old probe files
  and writes the new ones as `p_0`, `U_0`. Delete `postProcessing` first.

**Decomposed runs**

- `vela decomposePar -time <t>` on a moved mesh gives each processor the
  starting mesh. Workaround: set `startTime` to t first.
- v1912 `vela decomposePar` flips the sign of non-oriented surface fields
  (such as `Uf`) on processor faces.
- `vela reconstructPar` drops OpenFOAM 13/14 `collisionRecords`.
- Adaptive refinement with `backward` or Crank-Nicolson in v2412/v2606
  pimpleFoam drifts after cells next to a processor boundary are coarsened
  (p 3e-2). With a RAS model about 1e-4 remains even then (no fix yet).
- 2-D LES split along its empty direction (nut up to 41%).
- v2412 line-set samples on a processor face are written once, not twice.

**Moving and refining meshes**

- OpenFOAM 13/14 moving or refining meshes with `nOuterCorrectors 1` and
  different `U`/`UFinal` (or `h`/`hFinal`) settings (5e-3). Workaround: same
  settings, or two outer correctors.
- Adaptive refinement with `meanVelocityForce` restarts its pressure
  gradient at each mesh change; OpenFOAM 13 refiner with backward or
  Crank-Nicolson maps new faces plainly (U 1e-3 to 2e-2).
- v2606 cyclicAMI `cacheSize`: VelaCFD computes the weights every step and
  matches v2606 with the cache off.

**Reacting flow and fires**

- OpenFOAM 13/14 local time stepping ignores `minDeltaT`; OpenFOAM 14
  reversible reactions with very small equilibrium constants and seulex at
  loose tolerances follow OpenFOAM 13 (species up to 0.2%, DLR_A_LTS H
  9e-3); OpenFOAM 14 chemistry limited to a cellZone runs everywhere.
- OpenFOAM 13/14 coal with `devolatilisationModel none` never burns its char;
  coal rates use the ESI gas constant (5e-6 per step).
- `subModels { radiation on; }` is ignored for one-phase reacting and spray
  clouds. OpenFOAM 13/14 parcels at the fuel's critical temperature heat
  differently (aachenBomb gas 4e-3).
- OpenFOAM 14 `transonic yes`: a supersonic inlet passes a flux OpenFOAM 14
  leaves out (0.1%).

**Heat transfer, radiation and multiphase**

- P1 `MarshakRadiationFixedTemperature` on non-orthogonal meshes starts from
  `value`, not 4 sigma Trad^4 (first G up to 50% off). Workaround: set
  `value` to that.
- Non-orthogonal meshes with `fixedFluxPressure`: other pressure patches are
  refreshed before the solve (3e-6, 4e-4 with `waveTransmissive`). Buoyant
  cases with symmetry, slip or wedge patches set `p_rgh` from `p` with face
  values (1e-4).
- OpenFOAM 13/14 foamMultiRun with steady fluids and a transient (Euler)
  solid solves the solid as steady (26%).
- v2412/v2606 fireFoam pyrolysis panels with `moveMesh true` (panel T 0.7%);
  restarts of film-covered panels (4e-6, and the film's wall temperature is
  written as fixedValue).
- chtMultiRegionSimpleFoam (all ESI versions) and v2606 buoyantSimpleFoam
  ignore a fluid's `rhoMin`/`rhoMax`.
- v2606: `variableHeatTransfer` uses nut (1e-4);
  chtMultiRegionTwoPhaseEulerFoam leaves the relative velocity out of the
  Courant number; `speciesSorption` writes its field as `absorbedMass<specie>`, and
  `allowDesorption no` (written `no` rather than `false`) is reported unread; Lee mass
  transfer with a negative coefficient (0.1 K); with `solvePrimaryRegion
  false` a `velocityFilmShell` film never evolves.
- v1912/v2412 icoReactingMultiphaseInterFoam with evaporation drifts up to
  1e-4 K per step; OpenFOAM 13/14 multiphaseEuler stationary phases keep
  pre-clip fractions on symmetry, wedge and inletOutlet patches (2.6e-4).

**Schemes, boundary conditions and output**

- v2606/OpenFOAM 14 `cubic` on graded meshes and v2606 `limitedCubic(V)`
  (up to 1%); v2606 moving meshes with cached `iterativeGauss` gradients
  (4e-4).
- `flowRateOutletVelocity` and OpenFOAM 13/14 `swirlFlowRateInletVelocity`
  with `massFlowRate` and no `value` use `rhoOutlet`/`rhoInlet`.
  v2412/v2606 `uniformFixedGradient` without `value` (6e-5).
- snappyHexMesh v2412 with an inside-out part in a refinement surface, and
  OpenFOAM 14 blockMesh projected edges, give slightly different meshes.
- v1912 `fieldMinMax` rows are in a different order, and line sets that
  leave and re-enter the mesh get extra rows.
- OpenFOAM 13/14 cases run without an OpenFOAM install skip about 60
  `#includeFunc` functions (with a notice).

**Stops** (not wrong results)

- v2412 area films (`velocityFilmShell`) restarted with `backward`;
  `vela reconstructPar` of finite-area edge fields (use OpenFOAM's).
- OpenFOAM 13/14 `swirlInletVelocity` with `omega`/`rpm`: give
  `tangentialVelocity`, `origin` and `axis`.
- OpenFOAM 13/14 multi-region cases that are steady in every region and
  have intersection-mapped walls crash at the start.
- `vela decomposePar` with mapped patches with non-uniform offsets, and
  `vela reconstructPar` of OpenFOAM 13/14 refiner runs (use OpenFOAM's).
- Decomposed `manualInjection` in a steady cloud; decomposed steady cloud
  restarts (run `reconstructPar` first); cloud restarts from parcel files
  with subnormal numbers; PDRFoam restarts with the mesh in an earlier time;
  decomposed backward restarts with `flowRateInletVelocity massFlowRate`
  can hang when some processors have no inlet faces.

**Found after 0.12.1 was released** (fixes held for 0.13)

- More cases from the in-between ESI releases above, measured against those
  releases: `chtMultiRegionFoam` v2112 to v2212 with solid relaxation or
  non-orthogonal correctors (heater temperature 39% of its rise off);
  `externalWallHeatFluxTemperature` with emissivity and `thicknessLayers`,
  v2006 to v2212 (61% of the rise in v2212); coupled walls with
  `thicknessLayers`, v2112 to v2212 (28%); `solarLoad` `sunDirTracking`,
  v2306 to v2406, on runs longer than a day; interFoam-family runs with
  Crank-Nicolson, v2112 to v2212 (velocity up to 20%);
  `reactingTwoPhaseEulerFoam`, v2106 to v2212 (7%);
  `interCondensatingEvaporatingFoam`, v2006 to v2212 (12 to 17%);
  `twoPhaseEulerFoam` temperature, v2306 to v2406 (3e-4);
  `icoReactingMultiphaseInterFoam` melting, `coalChemistryFoam` (species up
  to 29%) and dense `MPPICFoam` columns (gas velocity up to 80 to 100%),
  v2006 to v2212.
- `surfaceFieldValue` of a flux (`phi`, `rhoPhi`, `alphaPhi0.<phase>`) on a
  cyclic or other coupled patch writes 0, in every OpenFOAM version. Volume
  fields on those patches are right.
- snappyHexMesh: a distance-mode refinement region can refine one cell more
  or less from run to run when a cell centre sits on its outer distance.
- OpenFOAM 13/14 film cases with symmetry-plane sides (such as splashPanel)
  slowly drift from OpenFOAM's film velocity next to the symmetry planes,
  by about 1e-7 per step.
- `icoReactingMultiphaseInterFoam` with v2412 and v2606 cases: interface
  normals use phase fractions slightly outside 0 to 1, where OpenFOAM limits
  them (about 1e-8 of the pressure).
- OpenFOAM 13 and 14 cases with backward time stepping and an adjustable
  time step: the first steps can be a few percent off in pressure and
  velocity, because the step before the first one is taken as the adjusted
  step instead of the controlDict's `deltaT`. Euler and fixed time steps are
  not affected.
- OpenFOAM 13 and 14 cases with a `clouds` model in constant/fvModels, in a
  solver without particle support (such as a multicomponentFluid fire), run
  without the particles and say nothing (fields up to 70% off in a fire
  with a water spray).
- Runs split across processors with `meanVelocityForce` and backward or
  Crank-Nicolson time stepping are up to 5% off in compressible and reacting
  cases. Restarting a split Crank-Nicolson run can be much further off in
  pressure (13% in an OpenFOAM 13 channel, 90% in a v2412 one). Serial runs,
  and Euler, are right.
- A cloud in a decomposed run whose cyclicAMI patches are split between
  processors silently loses the parcels that reach the AMI. Keep the AMI
  patches on one processor.
- v2306 and v2312 rhoSimpleFoam, rhoPimpleFoam, sonicFoam and reactingFoam
  cases with MRF zones add an energy term OpenFOAM only has from v2406
  (temperatures can be far off). fireFoam and the parcel solvers with MRF ask
  for a `div(phiMRF,p)` scheme they don't use.
- extrudeMesh: on v1912 to v2606 cases, a wedge extrusion of a patch that does
  not lie on a plane through the origin gives a wrongly placed mesh.
- createBaffles: on v1912 to v2606 cases with `internalFacesOnly false`, the
  boundary faces of a turned-round faceZone go to the master patch instead of
  the slave patch.
- Premixed flames: XiFoam (v1912 to v2606) applies an fvOptions energy source
  with the wrong sign; in XiFoam and OpenFOAM 13 XiFluid, limitTemperature and
  fixedTemperatureConstraint have no effect. OpenFOAM 13 XiFluid ignores a
  heatSource model, leaves a user source of b out of the fuel equation with
  an inhomogeneous or EGR mixture, and with backward time stepping gets the
  first steps, late ignition and restarts wrong (Xi and Tu 1-7% off).
  OpenFOAM 14 XiFluid ignores limitTemperature with a phase entry and sources
  of h.u or h.b, and applies a source of b only in part.
- OpenFOAM 13 multiphaseEuler (since 0.10.0) and v1912/v2412
  multiphaseInterFoam on a deforming moving mesh (a motion solver that changes
  cell volumes, such as displacementLaplacian) give wrong phase fractions and
  velocities. Rigidly moving meshes and non-conformal mixers are not affected.
- rhoReactingBuoyantFoam cases with MRF from v2406 on leave out the MRF
  pressure-work energy term, so results are slightly off.
- ESI v2006 to v2306 cases with moving walls (`movingWallVelocity`) and
  Crank-Nicolson can differ from OpenFOAM by up to 5e-3 (v2212
  floatingObject).
- snappyHexMesh (v2412/v2606): with layers on a surface that is also an
  internal faceZone, the post-layer mesh check can flag different faces than
  OpenFOAM near the `minVol` limit, so a different set of layers can be
  removed.
- decomposePar and `snappyHexMesh -parallel` (OpenFOAM 13/14 cases): a plain
  `coeffs` dictionary is used where OpenFOAM requires `<method>Coeffs` and
  stops.
- interFoam-family cases from OpenFOAM v1912 or an ESI release ignore a `rho`
  file in the start time, which OpenFOAM reads, so a restart whose `rho`
  doesn't match the mixture gives different results.
- OpenFOAM 13 and 14 multiphaseEuler cases with `pRefCell` or `pRefPoint`
  (closed domains) give wrong pressure and velocity on more than one
  processor (since 0.10.0). Serial runs are correct.
- snappyHexMesh: `refinementSurfaces` region entries without `gapLevel` lose
  the surface's gap refinement (v2212 and later cases), and `-parallel`
  meshes with `useTopologicalSnapDetection false` or a limited
  `nMedialAxisIter` can differ from OpenFOAM's.
- On OpenFOAM 13 and 14 cases, snappyHexMesh, collapseEdges and
  `checkMesh -meshQuality` use `minVol` as given, while OpenFOAM scales it by
  the cube of the mesh's smallest bounding-box span, so snapping and layer
  moves can give a different mesh.
- OpenFOAM 13 and 14 cases with an MRF zone and `meanVelocityForce`, split
  across processors and then restarted, are off (2% in a hydrogen flame, up
  to 72% of the pressure range in an incompressible channel). Serial runs,
  and split runs that are not restarted, match.
- A restarted OpenFOAM 13 or 14 case with `MRFnoSlip` walls and a WALE LES
  model starts with a slightly wrong eddy viscosity next to those walls
  (about 3e-5 relative).
- Decomposed kOmegaSST runs with a `Gauss harmonic` diffusion scheme: k and
  nut can be up to 0.5% off next to the processor boundaries.
- OpenFOAM v1912 to v2606 cases that give a time scheme for the
  compressibility term alone, such as `ddt(thermo:psi,p)`: the entry is
  ignored and the default time scheme is used. No tutorial does this.
- OpenFOAM 13 and 14 fires with a semi-implicit single-step reaction and
  `EhrrCoeff` above 0: the incident radiation can be about 12% off.
- OpenFOAM 13/14 cases with non-conformal couples split over processors and
  a RAS model with wall functions (kOmegaSST, kEpsilon) differ from
  OpenFOAM's own split run next to the couple where a processor boundary
  cuts it (in a small rotor case, nut up to 3e-4 relative after one step).
  Serial runs, and laminar, VoF and cavitation split runs, match. Workaround:
  run such cases serially.
- Cloud solvers other than `icoUncoupledKinematicParcelFoam` and `DPMFoam`
  stop when a parcel reaches a cyclic patch. In a decomposed run they leave
  a parcel's velocity unturned when it crosses a rotational cyclic between
  processors (a reacting sector case was 1e-2 m off). `DPMFoam` refuses
  plain cyclic patches.

## Known issues in 0.12.0

0.12.1 fixes the issues in this section. Any that remain are repeated above.

The 0.12.0 release has no Windows zip: it failed to build (a path type that
only Windows rejects). Use 0.12.1's.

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
