# Cases from newer OpenFOAM versions

VelaCFD reproduces OpenFOAM **v1912** (OpenCFD/ESI). It also reads case
files written for newer OpenFOAM releases: the ESI line up to **v2412**
and the OpenFOAM Foundation line (**v11–v13**, the `foamRun` solver
modules), and the syntax of ESI v2506–v2606 and OpenFOAM 14 cases. This
page lists what is translated, and where newer releases compute something
different from v1912.

Which v1912 and v2412 tutorials match, run or are refused, with the reason
for each, is listed in [tutorial compatibility](tutorial-compatibility.md).

## Which release's formulas a run follows

Where v2412 computes something differently from v1912, a solver run follows
the release named in the banner of the case's `system/controlDict`
(`| Version:  v2412 |`). With v2412 or later, the log starts with
`OpenFOAM v2412 forms (controlDict header)` and v2412's formulas apply.
With any other banner, or none, the run keeps v1912's, which is the default
and prints nothing. Set `VELA_OPENFOAM_DIALECT=v1912` or `v2412` to choose
the release yourself. Foundation cases (`foamRun`) keep their own forms.
Some v2412-only keywords (interIsoFoam's `reconstructionScheme`, the v2412
adjoint dictionaries) also select v2412's forms.

v2412 formulas applied so far: interFoam, interIsoFoam and overInterDyMFoam with `density variable` in turbulenceProperties run the turbulence model in its phase form, density-weighted by the mixture density and convected by `rhoPhi`, and, as v2412 does, without validating it first, so the first step sees `nut` as read (gate `interDensityV2412`); interFoam's phase-permeable walls, `prghPermeableAlphaTotalPressure` on `p_rgh` (set by the pressure equation: total pressure where the phase fraction is below `alphaMin`, the fixed-flux gradient elsewhere) and `permeableAlphaPressureInletOutletVelocity` on `U` (a wall to the phase, an inlet-outlet to the rest), as in the damBreakPermeable tutorial (gate `permeableV2412`); the near-wall distance of wall functions takes the faces of all wall patches together, so a cell in the corner between two wall patches sees both; `nutUBlendedWallFunction` bounds its
log-law term, `log(max(E y+, 1 + 1e-4))`; `inletOutlet` and `outletInlet`
without a `value` entry start from the cell values (v1912: from
`inletValue`/`outletValue`), which sets the first flux of compressible
solvers through the boundary density; `setFlow` vortex2D face flux;
the volumetric B-spline product order of adjoint shape optimisation;
particle tracking (a new particle is located from its cell's centre
starting in the tet a trial track goes furthest in, tet faces are hit only
below `-detA*SMALL`, and a particle that tracks backwards through 10 tets
stops; on a moving mesh the tet moves with the mesh's own cell centres,
not each cell's, and the hit cubic is solved as v2412's `cubicEqn` does,
fused multiply-adds included; a particle that hits a cyclicAMI face is
moved to where a ray along the whole step's displacement meets the faces
the AMI weights name, then on by the patch's `fraction` of that
displacement, untracked, and the AMI's point values enter the cell-point
interpolation, gate `dpmAmi`); MPPIC damping and packing corrections applied inside each tracking
stops); `manualInjection` ending at SOI + SMALL (v1912: ROOTVSMALL), which
spreads the parcels' injection times over 1e-15 s, and the pair-collision
interaction lists in the order of a hash set first sized for
max(128, nCells/100) cells (the hopper's collision records then match
v2412's serial run; v2412's own decomposed run differs from it, and the
few remaining record-order swaps follow OpenFOAM's comparison of parcel
addresses in memory); MPPIC damping and packing corrections applied inside each tracking
step from fields built before the injection, the normal size distribution
(`mu`, `sigma`) sampled through the normal CDF, and the patch-injection
point's random draws in v2412's order; DSMC's random points in a tet
(dsmcInitialise) and on an inflow face drawn in order (s, t, u); `hConst`
and `eConst` with Tref = Tstd (298.15 K) when `Tref` is absent; fvDOM's
2-D rays with the 3-D solid angle of theta = pi/2, dTheta = pi;
reactingEulerFoam's phase-fraction clamp to [SMALL, 1 - SMALL], its
internal-energy pressure work with `- contErr/rho` and its kinetic energy K
kept between steps (cells and boundary reset at each corrector, the
old level stored per step);
twoPhaseEulerFoam's second-phase pressure work `p ddt(alpha2)`;
interCondensatingEvaporatingFoam's phase change from the current
temperature with the mixture's implicit latent-heat source, `rhoCpPhi =
rhoPhi (Cp1 - Cp2) + phi rho2 Cp2`, rho kept as the phase-fraction mixture
and the interface curvature corrected after the phase fraction;
`oscillatingLinearMotion` with `omega` and `amplitude` as Function1s of
time and the optional `phaseShift` and `verticalShift`, `amplitude
sin(omega (t + phaseShift)) + verticalShift`; scalarTransport with a
`phase` in interFoam convecting with the last unlimited alpha flux
(`alphaPhiUn`, zero in v1912), writing its field itself after executing
and stopping its correctors below `tolerance` (default 1);
`dynamicRefineFvMesh` with a `solvers` dictionary of motion solvers
(v2412's is a dynamicMotionSolverListFvMesh): each mesh update refines at
the current points, then moves the mesh, the motion's initial points
(`points0`, written with the mesh) mapped through each refinement, a new
point's from its master point's plus its offset scaled by the
bounding-box spans (runs started at time 0, serial or decomposed: each
processor refines the cells the whole mesh selects, the bounding boxes
are those of the whole mesh; v1912 ignores the dictionary); with alpha
sub-cycles (`nAlphaSubCycles` above 1) v2412's interFoam also writes
`alpha.<phase>_0`, the step's starting alpha; multiphaseEulerFoam's phase-pair hash (`h(greater name,
seed h(lesser name))`, v1912 `h(a) + h(b)`), which sets the order its
drag models and their coefficients are visited in, and so which
coefficient goes with which phase pair in the pressure equation; and the
wall-distance and wall-function details listed with the adjoint and
the volumetric B-spline product order of adjoint shape optimisation; and
`regionSizeDistribution`'s files (v2412's set writers, raw `.xy` or
gnuplot `.gplt`, one file per field) and its droplet volume pi d^3/6; and
and the interface curvature corrected once per outer iteration, after the
phase fraction (and its `interfaceHeatResistance` model, see
[multiphase.md](multiphase.md#intercondensatingevaporatingfoam-cases));
`OptimisationSwitches { useCombinedWallPatch 0; }` in the controlDict keeps
the per-patch near-wall distance; and
the wall-distance and wall-function details listed with the adjoint and
interIsoFoam sections below; the meshWave wall distance on patches that
are not walls is their cell's distance (v2412 ends with
`y.correctBoundaryConditions()`; v1912 keeps the wave's face value), which
k-omega SST's F1/F2 see on inlet and outlet faces; `epsilonWallFunction`
and `omegaWallFunction` take their own `Cmu`, `kappa` and `E` (v1912 the
nut wall function's); the atmospheric conditions and `actuationDiskSource`
listed below (gate `v2412Atmospheric`).

Atmospheric boundary layer in v2412: `atmBoundaryLayerInletVelocity`, `K`,
`Epsilon` and the new `Omega` put the ground at the lowest point of the
patch along `zDir` (over all processors) plus the patch values `d`
(v1912's `zGround` is gone); k and epsilon carry the factor
sqrt(`C1` ln((z - ground + z0)/z0) + `C2`) (defaults 0 and 1); with
`initABL` (default true) the starting value is the profile rather than the
file's `value`. `atmNutkWallFunction` is the `nutkAtmRoughWallFunction`
law (`boundNut true` is refused). `actuationDiskSource` in v2412:
`variant Froude` or `variableScaling`, the reference velocity and density
the mean over the monitor cells (`monitorMethod points` with
`monitorCoeffs { points (...); }` or `upstreamPoint`, or `cellSet`), `Cp`
and `Ct` Function1s of the reference speed, `diskDir` a Function1 of time,
and the table `postProcessing/<disk>/<start>/actuationDiskSource.dat`
(`writeToFile`, `writeFileStart`, `writeFileEnd`); `sink false` stops, as
in v2412. In decomposed runs v2412 actuation disks are refused.

v2412's atmosphericModels library (gate `v2412AtmosphericModels`): the
`atmCoriolisUSource`, `atmAmbientTurbSource`, `atmBuoyancyTurbSource`,
`atmLengthScaleTurbSource` and `atmPlantCanopy{U,T,Turb}Source` options
with kEpsilon and kOmegaSST (they act on every cell whatever the
selection, read `Cmu`, `C1` and `C2` from the model's coefficients, and
read `Cd`, `LAD` and `qPlant` from the start time once for the case);
`atmEpsilonWallFunction` and `atmOmegaWallFunction` (log law at y + z0),
`atmAlphatkWallFunction` and `atmTurbulentHeatFluxTemperature` (`flux` or
`power`, with the solver's `alphaEff`); the `kL` model (k transported, L
from kappa y and the stratification, nut = Cmu(Rt) sqrt(k) L); the
`ObukhovLength` function object (`ObukhovLength` and `Ustar` fields);
`freestream` with a `freestreamBC` sub-condition; and the
`directionalMeshWave` wall distance, which takes for each cell the wall
point nearest once the component along `normal` is removed. Where the
temperature is uniform, kL's choice between its stable and unstable length
scale follows the sign of round-off in grad(T), in v2412 too, so such
cases (the atmFlatTerrain kL setups) only match where T varies.

## OpenFOAM v2412 (ESI) syntax

| Case file entry | Handling |
| --- | --- |
| `useImplicit true` on a coupled (cyclicAMI, cyclic) patch condition | approximated: v2412 assembles the coupling into one matrix; VelaCFD couples through the patch interface, which is what `useImplicit false` computes (the basic/simpleFoam/implicitAMI tutorial matches v2412 to 3e-11 with `useImplicit false`, and differs by 4e-2 in the face flux with `true`). |
| `streamLine` / `wallBoundedStreamLine` `direction forward \| backward \| bidirectional` | read (v1912's `trackForward` still works; giving both is an error). Bidirectional seeds a backward and a forward particle per seed point, written as separate tracks, as v2412 does. |
| Mesh in a time directory (`PDRMesh -overwrite` writes `0/polyMesh`) | the mesh is read from the latest time directory, at or before the start time, that has `polyMesh/faces`, else from `constant/polyMesh` (OpenFOAM's faces instance rule). `cellSet` selections of fvOptions are read next to it. |
| Function1 `table` with `file "<constant>/name"` | the table list is read from that file. `$FOAM_CASE/`, `<case>/`, `<constant>/` and `<system>/` expand in table and CSV file names. |
| `timeActivatedFileUpdate` `timeVsFile` names with `<system>/`, `<constant>/` | expanded. |
| `externalCoupledTemperature` `Tref` as a dictionary (`type expression; ...`) or other Function1 | read as a Function1 of the time, evaluated at each exchange (v1912 reads a number only). |
| `div(phi,Yi_h) Gauss multivariateSelection { Y scheme; ...; h scheme; }` (fireFoam, reactingFoam) | one limited scheme per field. |
| `div(phi,Yi_h) Gauss multivariateIndependent { Y scheme; ".*" scheme; }` (also v1912) | each specie and the energy convected with its own scheme (keys may be regular expressions). |
| Wall functions with `blending stepwise` | read; `stepwise` is v1912's behaviour. Other blendings are refused. |
| `sets { name { ... } }` (a dictionary instead of a list) in `sets` function objects | read. |
| `plane` surfaces without `planeType` (`point`/`normal` given directly or in `pointAndNormalDict`) | read as `pointAndNormal`. |
| fvOptions `semiImplicitSource` with `sources { field (Su Sp); }` or `{ explicit Su; implicit Sp; }` | read (v1912's `injectionRateSuSp` still works); explicit/implicit are constants, a Function1 of time, or (explicit, scalar fields, v2412) `type exprField` with `expression`, `variables` and `functions<scalar>`. |
| `relaxationFactors` given as a Function1 of time (`U table (...)`) | evaluated at the current time. |
| `$var` lines at keyword position whose variable is undefined, and `${/$LESModel}`-style nested names | skipped with a warning (OpenFOAM skips them silently) / expanded. |
| Lagrangian `normalDistribution` with `mu`/`sigma` | read (v1912's `expectation`/`variance` still work). |
| Reacting parcels with `volumeUpdateMethod constantRho \| constantVolume` | read (v1912's `constantVolume` still works); `updateRhoAndVolume` is refused. |
| `fanPressure` with a `fanCurve` Function1 instead of `file` | read. |
| File names starting with an environment variable (`$FOAM_TUTORIALS/resources/...`) | expanded from the environment. |
| `hConst`/`eConst` with `Tref` and `Href`/`Eref` (Foundation: `hsRef`/`esRef`) | the sensible energy is `Cp (T - Tref) + Href`. Without `Tref` it stays v1912's `Cp T`, except in cases written by v2412 (their `controlDict` banner) and Foundation cases, where `Tref` defaults to `Tstd` as there. The level changes no result, only residual normalisations. |
| `viewFactor` radiation with no `constant/<region>/finalAgglom` (v2412's `viewFactorsGen` no longer agglomerates faces) | each wall face is its own radiating surface, as v2412; the view factors (`F`, `globalFaceFaces`, `mapDist`) are read as before. Matches v2412 on multiRegionHeaterRadiation and externalSolarLoad. In v1912 cases a missing `finalAgglom` stays an error. |
| `mappedPatch` walls between regions with `sampleMode nearestPatchFaceAMI` (and `AMIMethod faceAreaWeightAMI`, `requireMatch`, `maxDistance2`, `minCosAngle`, as v2412's `createPatch` autoPatch writes them) | the coupled temperature conditions (`turbulentTemperatureCoupledBaffleMixed`, `turbulentTemperatureRadCoupledMixed`) take the neighbour's face-cell temperature, `kappa*deltaCoeffs` and `qr` as face-area-weighted sums over the faces each face overlaps, so regions meshed on their own need not match face for face. With `requireMatch false` the weights are the overlaps over the face's own area. Refused with `useImplicit`, `thermalInertia`, humidity, two-phase Euler and film regions, and for other AMI methods. Matches v2412 to round-off on multiRegionHeater_autoPatch. |
| `thicknessLayers`/`kappaLayers` on `turbulentTemperatureRadCoupledMixed` | in cases written by v2412 the layers' conductance `1/(sum(thickness/kappa) + SMALL)` acts in series with the neighbour's `kappa*deltaCoeffs`, and the condition keeps the neighbour's face-cell temperature as its reference, as v2412 (v1912 replaces the neighbour's conductance by the layers' and takes the neighbour's wall temperature). Refused with `thermalInertia` in that form. Matches v2412 on externalCoupledHeater (chtMultiRegionSimpleFoam). |
| `wallDist` (meshWave) on patches that are not walls | in cases written by v2412 inlets, outlets and other non-wall patches take the distance of their cells (v2412 evaluates `wallDist`'s zeroGradient patches; v1912 keeps the wave's face distance). kOmegaSST's `F2`, and so `nut` on an inlet, depends on it. Matches v2412 on airRecirculationRoom/steady (rhoSimpleFoam, 627k cells) to 1e-9 in the flow after 2 iterations. |
| `createPatch -allRegions` and `constructFrom autoPatch` | regions in `regionProperties` order (by type, sorted); every pair of the listed patches (names or groups) of two regions whose `faceAreaWeightAMI` overlaps becomes a pair of patches `<region>_to_<other>` sampling each other, the faces more than half covered (or overlapping one of the other side that is) moved to them, and the AMI entries written as v2412 writes them. Builds multiRegionHeater_autoPatch's meshes identical to v2412's. Other AMI methods, `triMode`, `areaNormalisationMode` and `-dict` with `-allRegions` are refused. |
| `compressible::turbulentTemperatureRadCoupledMixed` with `useImplicit true` (chtMultiRegionFoam, chtMultiRegionSimpleFoam), or `coupledEnergyField true` in `system/fvSolution` | the energies of all regions are solved as one matrix each outer corrector, the coupled wall faces joining the two regions' cells, as v2412's `fvMatrixAssembly`: fluids add their energy equation, solids theirs, then the system is solved with the first fluid's `h` solver (not the `Final` one), the thermos are corrected, and only then do the fluids run their pressure correctors and turbulence. Each side's energy jump is taken at its wall temperature as it was before the wall's update. Both sides of a wall must be implicit and match face for face (splitMeshRegions walls); refused with radiation on the wall (`qr`/`qrNbr`), `thermalInertia`, `thicknessLayers`, anisotropic or `betavSolid` solids, humidity walls, two-phase Euler and film regions, solidFoam and decomposed runs. Matches v2412 to round-off on 2DImplicitCyclic, cpuCabinet and snappyMultiRegionHeaterImplicit. |
| Empty lists written as a bare size (`List<label> 0;` in binary `faceZones`) | read. |
| `patchProbes` with one `patch` instead of `patches` | read. |
| `wallShearStress` `writeFields false` | the field is not written; the statistics file still is. |
| `foamChemistryFile "<constant>/<region>/reactions"` in a region | `<constant>` is the case's `constant` directory, as in OpenFOAM. |
| `libs` naming newer library names (`utilityFunctionObjects`, `overset`, `rigidBodyMeshMotion`, `atmosphericModels`, ...) | accepted quietly. |
| Solar load `sunDirectionModel constant \| tracking`, `sunLoadModel constant \| fairWeather \| theoreticalMaximum` | read as v1912's `sunDirConstant`, `sunDirTracking`, `sunLoadConstant`, ... |
| `multiphaseEuler::alphaContactAngle` | read as `alphaContactAngle`. |
| `cosine` Function1; `period` instead of `frequency` for `sine`/`square`/`cosine`; fvSolution `norm default \| L1_scaled \| none`, GAMG `updateInterval`; `fusedGauss` grad/div/laplacian schemes, `libs (fusedFiniteVolume)` | read; `fusedGauss` is `Gauss` with fused loops, so it runs as `Gauss`. `norm none` leaves the residuals unnormalised (factor 1). |
| Entries OpenFOAM itself never reads that v2412 tutorials carry: probes `name`, scalarTransport `write`, `enabled` in a function object's fvOptions (fv options read `active`), `fixedLocations` in `sets`, alpha controls left in `PIMPLE` | listed with `-notices all` only, so `-strict` accepts them. |
| `step` and `expression` Function1 types (`expression #{ (arg() < 60) ? 273 : 308 #}`) | read; expressions take arithmetic, the usual functions, comparisons, `&&`, `\|\|`, `!` and `?:`, with `arg()` and `time()` both the argument. `variables` and `functions` in an expression are refused. |
| `compressible::thermalBaffle` with `internal false` | a one-sided baffle: the solid region is extruded from an outside wall and its `top` is an ordinary patch with its own condition (roomWithThickCeiling matches v2412 to 1e-7). |
| `cuttingPlane` surfaces (and surfaceFieldValue `sampledSurface` cuttingPlanes) with `isoMethod topo`, v2412's default | cut as v2412: marching tetrahedra over the face-triangle/cell-centre decomposition (tet cells as they are), cut points snapped to an edge end within 1% of the edge (`snap`, default true), and with `regularise` (default diagcell) each cell's triangles merged into the polygons of their outer loops (diagcell also drops the points on face diagonals; `cell`, `partial` and `full` keep them; `clean` also erodes open edges; `none` keeps the triangles); `offsets`, `bounds` (cells whose centre is outside are not cut). Point values (`interpolate`) are cellPoint in the cell of the point's first face (v2412's cellPointWeight: the first of the cell's tets, fanned from the faces' tet base points, holding the point, else the nearest tet). In decomposed runs cuttingPlanes and isoSurfaces are cut on each processor as v2412 does (processor faces with v2412's tet base points, picked by the lower processor with both cells' centres; point values with cellPoint across the processor boundaries, the processors' surfaces merged as v2412's writers merge them; refused with `regularise clean`); coupled patches, `zones` and `average` are refused; `isoMethod cell` is cut with the point algorithm (approximated). |
| `cuttingPlane` and `isoSurface` surfaces (and surfaceFieldValue `sampledSurface` cuttingPlanes, and `isoSurfaceTopo`) with `isoMethod topo`, v2412's default | cut as v2412: marching tetrahedra over the face-triangle/cell-centre decomposition (tet cells as they are), cut points snapped to an edge end within 1% of the edge (`snap`, default true), and with `regularise` (default diagcell) each cell's triangles merged into the polygons of their outer loops (diagcell also drops the points on face diagonals; `cell`, `partial` and `full` keep them; `clean` also erodes open edges; `none` keeps the triangles); `offsets` (cuttingPlane) or `isoValues` (isoSurface, cut from the field and its volPointInterpolation point values), `bounds` (cells whose centre is outside are not cut). Point values (`interpolate`) are cellPoint in the cell of the point's first face (v2412's cellPointWeight: the first of the cell's tets, fanned from the faces' tet base points, holding the point, else the nearest tet). In decomposed runs cuttingPlanes and isoSurfaces are cut on each processor as v2412 does (processor faces with v2412's tet base points, picked by the lower processor with both cells' centres; point values with cellPoint across the processor boundaries, the processors' surfaces merged as v2412's writers merge them; refused with `regularise clean`); coupled patches, `zones`, `average` and isoSurface `triangulate true` are refused; `isoMethod cell` is cut with the point algorithm (approximated). |
| `cuttingPlane`, `isoSurface` and `distanceSurface` surfaces (and surfaceFieldValue `sampledSurface` cuttingPlanes, and `isoSurfaceTopo`) with `isoMethod topo`, v2412's default | cut as v2412: marching tetrahedra over the face-triangle/cell-centre decomposition (tet cells as they are), cut points snapped to an edge end within 1% of the edge (`snap`, default true), and with `regularise` (default diagcell) each cell's triangles merged into the polygons of their outer loops (diagcell also drops the points on face diagonals; `cell`, `partial` and `full` keep them; `clean` also erodes open edges; `none` keeps the triangles); `offsets` (cuttingPlane) or `isoValues` (isoSurface, cut from the field and its volPointInterpolation point values), distanceSurface's `distance` (default 0) and `signed` (default true; at distance 0 the cells whose bounding box grown by a tenth of its diagonal misses their nearest surface point are not cut; `topology` other than none is refused), `bounds` (cells whose centre is outside are not cut). Point values (`interpolate`) are cellPoint in the cell of the point's first face (v2412's cellPointWeight: the first of the cell's tets, fanned from the faces' tet base points, holding the point, else the nearest tet). In decomposed runs cuttingPlanes and isoSurfaces are cut on each processor as v2412 does (processor faces with v2412's tet base points, picked by the lower processor with both cells' centres; point values with cellPoint across the processor boundaries, the processors' surfaces merged as v2412's writers merge them; refused with `regularise clean`); coupled patches, `zones`, `average` and isoSurface `triangulate true` are refused; `isoMethod cell` is cut with the point algorithm (approximated). |
| Coordinate systems with `rotation axisAngle;` (and `axis`, `angle`, `degrees`) in the system itself; fluxSummary `mode cellZoneAndDirection`; a surface's own `surfaceFormat` and `formatOptions`, the writers' `scale` and `transform` (with `rotationCentre`), the cuttingPlane `transform` (or `coordinateSystem`) | as v2412: the axisAngle rotation is the quaternion's (identity for a zero angle or axis); fluxSummary takes the faces between the cellZone and the rest whose normal is within `tolerance` of the direction (or its opposite, flipped) and splits them into connected regions `<zone>:faceZone<i>` (decomposed runs and coupled patches are refused); formatOptions are merged as v2412 (every `default`, then every format entry, the surface's last), points are rotated about `rotationCentre`, moved by `origin` and scaled, vector fields rotated; the ensight writer is binary by default and writes v2412's `fieldsDict` state file. A surface format other than vtk or ensight under a vtk or ensight function object is written in the function object's format (ignored notice). |
| SpalartAllmarasDES/DDES/IDDES and the `vanDriest` delta | run as v2412: the `ft2` term is a switch, off by default (v1912 always has it), and `lowReCorrection false` leaves psi at 0, as v2412; vanDriest takes the y* of every cell's nearest wall face and treats y+ above 500 as undamped (v1912 stops its wave there). `useSigma true` and DDES `shielding` other than standard are refused. |
| `SpalartAllmaras` with `nutkWallFunction`, `nutkRoughWallFunction` or `nutkAtmRoughWallFunction` walls | runs as v2412: the wall functions take v2412's k estimate, cbrt(fv1) nuTilda sqrt(2/0.09) \|symm(grad(U))\| (v1912 and OpenFOAM 13 have k = 0 there). |
| `CrankNicolson` | runs as v2412: the old-time `ddt0` fields (and `ddtCorr`'s) advance once per time step, at their first use (v1912 re-evaluates them at each use, which changes the second and later steps). |
| interFoam's alpha equation with `CrankNicolson` | runs as v2412: the high-order alpha flux takes phi and alpha (v1912: the Crank-Nicolson blends of both); MPPICInterFoam keeps the blends, as in v2412. |
| `speciesSorption` (mass fraction) and `enthalpySorption` (temperature) conditions with the `patchCellsSource` fvOptions (rhoReactingFoam) | run as v2412: Langmuir equilibrium (cEq = max kl X p/(1 + kl X p)) with PseudoFirstOrder kinetics, the adsorbed mass integrated at every update of the condition (once per species equation), and its enthalpy (table or Hvap estimate, plus the specie Hs with `includeHs`); the sources go to the face cells once per time step. `absorbedMass<specie>` is written. Other equilibrium and kinematic models are refused, as is `patchCellsSource` of U. |
| `laminar { model generalizedNewtonian; viscosityModel powerLaw; n ..; nuMin ..; nuMax ..; }` | runs as v2412: nu = max(nuMin, min(nuMax, nu sr^(n-1))) with sr = sqrt(2)\|symm(grad(U))\| and the transport nu (mu/rho in compressible solvers), written as `generalizedNewtonian:nu`; the other viscosity models are refused. |
| `rhoCentralFoam` with a moving mesh (`constant/dynamicMeshDict`; v2412 merged `rhoCentralDyMFoam` into it) | runs as `rhoCentralDyMFoam` when the controlDict banner says v2412 (the same algorithm). |
| Function objects in v2412 form: field names without the object's name (`L_P`, not `proudmanAcousticPower1:L_P`) unless `useNamePrefix true`; `norm` (L1, L2, Lp, max, composite, divisorField); `LambVector`; `histogram` models; momentum `writeMomentum`; valueAverage `windowType` (`approximate`, `none`; `exact` is refused) and its `regionFunctionObject.dat`; yPlus of `nutkWallFunction` patches with v2412's viscous-sublayer branch | as v2412 (gate `v2412FunctionObjects`). |
| `div(phi,U) Gauss CoBlended Co1 scheme1 Co2 scheme2` | runs (in every release): scheme1 below Courant number Co1, scheme2 above Co2, blended between, as OpenFOAM. |
| `compressible::thermalShell` (finite-area thermal shell) | the shell temperature `Ts_<region>` on the area mesh of the wall faces, with qr and the faOptions `externalHeatFluxSource` (power, flux, coefficient) and `contactHeatFluxSource` (kappaMethod fluidThermo); each patch of a regex entry gets its own shell, as in v2412 (hotRoomWithThermalShell matches v2412 to 1e-8). As v2412, the shell evolves at every update of the wall (again in each outer corrector), and the wall is a fixed value of the energy. `makeFaMesh` reads `polyMeshPatches` as v2412 regular expressions. |
| probes `fixedLocations false` | the probes keep their cells and sample the cell value whatever the `interpolationScheme` (as v1912, which ignores the scheme then). With the default `true`, OpenFOAM finds the cells again after each mesh motion; VelaCFD keeps the initial cells and says so in a notice. |
| cyclicACMI `scale` (a `PatchFunction1` of time scaling the overlap, damBreakLeakage) | interFoam on static meshes: at each new time step the masks become clamp(scale(t)*mask, 1e-10, 1 - 1e-10), the coupled faces take the raw area times the mask and their `nonOverlapPatch` faces the raw area times 1 - mask, and the cells next to them get their volumes and centres again (`cyclicACMIPolyPatch::updateAreas`); weights and delta coefficients are kept. The owner patch's scale is used (cloned onto the neighbour patch). Refused in the other solvers, on moving meshes, with alpha sub-cycles and with a wall `nonOverlapPatch`. |
| `uniformFixedValue` with `uniformValue { type expression; variables (...); expression #{ ... #}; }` (a patch expression `PatchFunction1`, squareBendLiq) | evaluated on the patch at every update with the run's fields, in the language of `exprFixedValue` plus `internalField(f)`, `snGrad(f)`, `deltaT()` and `arg()`. `functions<scalar>`/`functions<vector>` entries are accepted when the expression does not call them and refused by name when it does; `neighbourField()` is refused. |

## v2412 computations selected by the case's banner

A case whose `system/controlDict` banner names an ESI release of 2412 or
later (`Version:  v2412` in the comment before `FoamFile`) runs with the
v2412 forms where VelaCFD has them; any other ESI case keeps v1912's.

- **cyclicAMI weights**: v2412's advancing-front walk. Face areas are the
  face triangles' area vectors projected on the face normal; the search for
  a target face starts at the source face's bounding-box centre (radius:
  half the box diagonal), else takes the nearest face anywhere, but the
  walk itself starts from source face 0 and target face 0 without a search
  (v2412's `faceAreaWeightAMI::calculate`), so where the target patch is in
  pieces that share no edge the restarts add overlaps across the pieces
  (gate `ami2412Start`); a stalled
  front skips the targets the last face visited; source faces covered less
  than 95% are walked again from the nearest target of each of their
  vertices, keeping the overlaps already found. The `AMIWeights` sums of
  the rotatingFanInRoom tutorial are identical to v2412's.
  A pair split between processors is v2412's distributed AMI: each
  processor walks its own source faces, in its order, against the target
  faces whose bounding boxes overlap the leaf boxes of an AABB tree of its
  source faces (its own processor's first, then the others in processor
  order); a target face's overlaps are its own processor's walk's first,
  then the others' in processor order. Where the walk depends on the face
  order (warped faces) these weights differ from the serial ones, as
  v2412's; the decomposed `AMIWeights` files of the propeller tutorial are
  identical to v2606's. (v1912 forms keep one walk over the gathered pair.)
- **Implicit cyclicAMI** (`useImplicit true` on a scalar field's cyclicAMI
  pair): the field's matrices couple the two sides as v2412's assembled
  matrix does. Each overlap of an owner-side face (the patch with the
  lower index) with a neighbour-side face is a matrix face with the owner
  side's coefficient times its AMI weight in both rows, the neighbour
  cells' diagonals take those instead of their own faces' coefficients,
  and the flux through the neighbour-side faces comes from the same
  overlap coefficients. Symmetric matrices only (the pressure equations);
  refused with lowWeightCorrection, on one side only, in decomposed runs,
  on vector fields and outside v2412 cases. The simpleFoam implicitAMI
  tutorial matches v2412 to 3e-11.
- **cyclicACMI**: v2412 splits a face's area between the coupled face,
  max(tol, mask), and its nonOverlapPatch face, 1 - min(max(mask, tol),
  1 - tol), with the mask the overlap clamped to [0, 1] (v1912 clamps the
  mask to [tol, 1 - tol] for both). A `scale` entry on the owner patch (a
  Function1 of time) multiplies the mask, kept within [tol, 1 - tol]; it is
  evaluated at the start time and once each time step at the first
  momentum matrix, and the face areas of both halves and their
  nonOverlapPatches follow (pimpleFoam and simpleFoam on static meshes;
  refused elsewhere). The meshWave wall distance skips nonOverlapPatch
  faces with at most half of their area as wall ("more cyclic than wall":
  no seed, no near-wall correction, no value across the AMI). The
  TJunctionSwitching tutorial matches v2412 to 1e-10 through its switch
  with upwind convection (its limitedLinear schemes add the round-off of
  a uniform start field, 3e-4 in k after one step).
- **Near-wall distance** (wall functions, `wallDist` corrections): all wall
  patches are taken as one patch, so a cell in a corner between two wall
  patches measures to the nearest face of either (v2412
  `useCombinedWallPatch`).
- **omegaWallFunction `blending`**: v2412's `stepwise`, `binomial` (with
  exponent `n`, default 2; the default blending), `max`, `exponential` and
  `tanh` forms of the wall-cell omega; G is set by the wall function except
  in the viscous sublayer of `stepwise`. Gate `omegaBlending2412`.
- **nutUSpaldingWallFunction `tolerance`** other than 0.01, and
  **`wallDist { method exactDistance; }`** (the exact distance to the wall
  faces' triangles), which v1912 does not have.
- **Coupled patch values after field functions** (v2306+'s
  `localConsistency`): the cyclic and cyclicAMI patch values of the field
  function objects (`Q`, `vorticity`, `enstrophy`, `mag`, `magSqr`, `add`,
  `subtract`, `Lambda2`, `flowType`, `lambVector`, `MachNo`, `log`, `pow`,
  `derivedFields`) are evaluated again from their cell values (the
  weighted average of both sides), not computed from the gradient's patch
  values as v1912 does; processor patches keep the latter, as v2412.
- **AMIWeights `writeFields true`**: the weight sums of each face of both
  sides as `<patch>_src.vtp` / `<patch>_tgt.vtp` in
  `postProcessing/<name>/<time>/`, as v2412; decomposed runs write the
  whole patch on the master, the processors' points merged as v2412's
  `PatchTools::gatherAndMerge` merges them (a point shared by processors
  kept once, on its lowest processor's copy when that copy is on the
  patch). v2606's binary files break the line after a base64 block only
  when it ends with padding.
- **propellerInfo** function object (v2412 only): the forces of the
  propeller patches as J, KT, 10 KQ and eta0 in `propellerPerformance.dat`
  each execution, and at write times the velocity on a sample disk
  (`sampleDisk` rings r1..r2 about `axis`, angles from `alphaAxis`) in
  `wake.dat`, `axialWake.dat` and a vtk disk
  (`surfaces/<time>/disk.vtp`). As v2412: the disk's cells are found once,
  at the first execution, and kept while the mesh moves; the
  `interpolationScheme` read is the object's own (`cell` by default), not
  the one inside `sampleDisk`; velocities on the disk are written as
  cylindrical (r, angle, axial) triples. For a disk from the centre (r1 0)
  v2412's wake files take each ring's values from the next ring and read
  past the last point; Vela writes the rows that exist. `rotationMode MRF`
  is refused (gate `propellerInfo2412`).
- **cyclicAMI `useImplicit true`** (scalar fields, v2412 only): the
  equation is solved as one matrix in which each AMI overlap (source face
  i, target face j) is a face between their cells with coefficient
  w_ij times the source face's coefficient, faces in upper-triangular
  order, as v2412's lduPrimitiveMeshAssembly builds it; the flux on the
  target side is the sum over those faces. Converged answers equal the
  explicit coupling; the solver's path differs. Refused by name:
  decomposed runs, GAMG (solver or preconditioner), non-symmetric
  equations and vector fields (gate `implicitAMI2412`).
- **SpalartAllmarasDES / DDES / IDDES**: v2412 builds them on its
  Spalart-Allmaras base, where the ft2 trip term is the switch `ft2`
  (default off; v1912 always has it), and `turbulenceFields` can write the
  DES fields `fd` (the DDES shielding function) and `LESRegion`
  (SpalartAllmarasDES and DDES; `LESRegion` also kOmegaSSTDES and DDES).
  `useSigma` (all but kOmegaSSTIDDES) replaces the strain by the sigma
  strain (`Ctrans`) where the model is in LES mode, and the DDES models
  then read `Cd1Sigma` instead of `Cd1`; SpalartAllmarasIDDES takes
  `fe false` (Gritskevich et al. 2011). `shielding ZDES2020` (the ZDES
  mode 2 shielding, which needs the wall normals: `wallDist { method
  exactDistance; nRequired yes; }` gives each cell the unit normal of its
  nearest wall triangle) and the DEShybrid scheme's optional eighth number,
  the nut limiter, as v2412 reads it (an integer such as `10` reads as 0,
  no limiter; `10.0` limits). Gates `des2412`, `les2412` and `zdes2412`;
  the vortexShed tutorial matches v2412 to 2e-9.
- **LES deltas `DeltaOmegaTilde` and `SLADelta`** (DES models): the largest
  vorticity-normal extent of the cell, recomputed at every turbulence
  correction; SLADelta scales it by the shear-layer function of the
  neighbour-averaged vortex tilting measure (refused on meshes with cyclic
  or processor patches). Gate `les2412`.
- **Wall distance on non-wall patches** (meshWave): the cell's distance
  (v2412 ends with `y.correctBoundaryConditions()`), which kOmegaSST's F2,
  and so nut on inlets and outlets, uses. wingMotion2D_simpleFoam matches
  v2412 to 9e-10. Gate `les2412`.
- **vanDriest LES delta**: y* comes from each cell's nearest wall
  (v2412's wallDistAddressing; a cell with a face on a wall takes it from
  mesh face i + j, i the position of its first wall face in the list of
  all wall faces and j that of its nearest one, as v2412's
  correctBoundaryCells does), the wave is not cut at y+ = 500, and beyond
  y+ = 500 the damping is off. Gate `turbulentInflow2412`.
- **propellerInfo** function object (`rotationMode specified`):
  propellerPerformance.dat, the sampled disk (wake.dat, axialWake.dat and
  the vtk surface) and the results in functionObjectProperties, as v2412
  writes them, including v2412's shifted ring index for a disk that
  starts at the axis (`r1` 0). Gate `propellerInfo2412`.
- **yPlus `writeFields`** (default true) and `useWallFunction` (`false` is
  refused).
- **interfaceTrackingFvMesh**: the v2412 finite-area layout
  (`constant/finite-area/faMesh`, area fields in `<time>/finite-area`).
- **Mesh motion**: `surfaceDisplacement` clips each point's move to the
  length of `deltaT*velocity` (v1912: each component to that component),
  and `displacementSBRStress` updates the cellMotion boundary values before
  it takes the gradient of the cell displacement (v1912 uses the previous
  solve's values). Gate `moveDynamicMesh2412` (SnakeRiverCanyon).
- **dynamicMotionSolverFvMeshAMI** (pimpleFoam, a solidBody motion, one
  cyclicAMI pair; the mixerVesselAMI2D-topologyChange tutorial): at every
  update, the first included, the AMI of the original faces at the new
  points splits the pair's faces 1-to-1: each face with more than one
  overlap gets a copy per further overlap (same points and cell), the
  copies after the original faces. As in v2412, a source face's area is
  its original's at the old points times the AMI weight, the target's the
  opposite; the face centres stay those of the points (v2412 reads
  `moveFaceCentres` only from a mesh that it wrote with `createAMIFaces`);
  the cells keep the volumes and centres the copies give them (v2412
  builds the cell geometry before it sets the split areas, so the cells
  next to the AMI come out larger); V0 is the previous mesh's volumes;
  the mesh fluxes of the source side scale by the split area over the
  face's geometric area and the target's are the opposite of their
  partner's; U is interpolated to Uf before CorrectPhi. The mesh is
  written at write times with `createAMIFaces`, `srcSize`, `tgtSize` and
  `moveFaceCentres 0`. The tutorial's first steps match v2412 to 1e-11.
  Decomposed runs follow v2412's distributed AMI: the AMI of the pair
  gathered over the processors splits each processor's own faces (its
  originals, then its copies), and a face's partner may sit on another
  processor (one-donor halo; the target side's mesh fluxes come from the
  gathered source side). The tutorial on 2 and 4 processors matches
  v2412's decomposed runs to 2e-11 over 10 steps. The gathered pair is
  walked in the undecomposed face order (from faceProcAddressing), so each
  processor's split is the serial run's split restricted to it (v2412's
  distributed AMI orders some faces' overlaps differently, which only
  permutes the copies of those faces). `vela reconstructPar` puts the
  split processor meshes together as the serial run splits them and
  reconstructs the fields onto that mesh (v2412's reconstructPar stops on
  the missing pointProcAddressing, and its reconstructParMesh aborts on
  such a case); the reconstructed 2- and 4-processor runs match the serial
  v2412 run, mesh and AMI face values included.
  A restart from such a mesh, other motion solvers,
  cyclicACMI or periodic AMI, `lowWeightCorrection` and faces that
  overlap nothing are refused. Gate `amiTopology2412` (a 2-D annulus, 5
  steps, 1e-13; the same case without the split fails it).
- **Crank-Nicolson `ddt0`** (every field, ddtCorr's U and phi,
  ddt(rho,U), the mesh flux): advanced at the first call of a time step
  only; v1912 advances it again on every call (every outer corrector).
- **VoF `alphaEqn.H`** (interFoam, compressibleInterFoam and the others
  that share it, not MPPICInterFoam): with Crank-Nicolson the high-order
  alpha flux is `flux(phi, alpha1)`, not v1912's `phiCN` and alpha blend.
- **rigidBodyMotion `accelerationRelaxation`**: a Function1 of the motion
  state's (new) time; v1912 reads a number. floatingObject matches v2412
  to 1e-8 over 10 steps once the body moves. Gate `floatingObjectV2412`.
- **movingWallVelocity old face centres**: `face::centre` of the old
  points, whose rounding differs from the mesh face centres, so a wall at
  rest gets a round-off velocity; at an open `pressureInletOutletVelocity`
  atmosphere the sign of the resulting first-step flux picks inflow or
  outflow. v1912 computes the same, but Vela keeps the mesh face centres
  there: on a closed domain the round-off wall flux passes adjustPhi in
  OpenFOAM only together with the round-off point motion of its rigid-body
  transform, which Vela does not reproduce bit for bit.

Gate `ami2412` (stored v2412 results of an annular-sector case with a
curved non-conformal AMI and corner wall cells) checks the first two; the
same case with a v1912 banner fails it.

## Newer releases: ESI v2506-v2606 and OpenFOAM 14

Cases written by ESI v2506, v2512 or v2606 follow v2412's forms (their
banner is v2412 or later). v2606 changed heat diffusion in solids with
anisotropic conductivity (harmonic face-normal interpolation whatever the
scheme) and in solids with several materials across cell zones. VelaCFD
follows v2412 there: when a v2606 case's `thermophysicalProperties` uses an
anisotropic transport (`...AnIso`) or `pureZoneMixture`, the log says
`solid heat diffusion follows v2412, not v2606` and an approximated notice
is recorded.

v2606's kinematicParcelFoam adds the parcels' momentum source to the gas as
`invRhoInf*parcels.SU(U)`. v2412 adds `parcels.SU(U, true)`, which leaves the
source `rhoInf` times larger. v2606's `coneNozzleInjection` with
`injectionMethod disc` puts each parcel at the radius fraction `sqrt(rnd)`
between the inner and outer diameters (v2412: `rnd`), and reads the speed as
`Umag` (`UMag` still works). VelaCFD follows the case's banner for all three.

v2606 renamed the thermal shell's fields (`compressible::thermalShell`):
the shell fields carry no region suffix unless `suffixing` asks for one
(`default` or a true switch gives `_<region>`, any other word is the suffix
itself), and the entries `Ts`, `h` and `qs` name them (defaults `Ts`, `h`,
`qs` plus the suffix). The gas temperature is `Tprimary` (default `T`; the
old `T` entry is still read). The faOptions `externalHeatFluxSource` and
`contactHeatFluxSource` name the shell temperature `Ts` (old name `T`), and
v2606 looks for the faOptions file in `constant/finite-area/`, then
`system/finite-area/`, before the v2412 places `constant/faOptions` and
`system/faOptions`. VelaCFD reads all of these on v2606 cases.

v2606 cases can also put shells on named area meshes (`area <name>` in the
thermalShell entry, as in `hotRoomWithThermalShell.multi-area`).
`vela makeFaMesh -allAreas` builds every area that
`constant/finite-area/regionProperties` lists (`-area-region <name>` builds
one). It reads each definition from `system/finite-area/<area>/faMeshDefinition`,
else from `system/finite-area/faMeshDefinition.<area>`, and writes
`constant/finite-area/<area>/faMesh`. A shell on a named area reads its
faSchemes and faSolution from `system/finite-area/<area>/`, and its fields from
`<time>/finite-area/<area>/`, where it also writes them. Its faOptions come from
`faOptions.<area>` in `constant/finite-area/`, then `system/finite-area/`.
Named areas are refused before v2606. OpenFOAM v2606 aborts on
`externalHeatFluxSource` with `mode flux` (it reads `q` into the power
function), while VelaCFD applies the flux.

Other v2606 rules VelaCFD follows by the banner: `buoyantSimpleFoam` limits
the density to `rhoMin` and `rhoMax`, `variableHeatTransfer` takes the
effective viscosity in its Reynolds number, the two-phase multi-region Courant
number includes the phases' relative velocity, and `speciesSorption` reads
`allowDesorption` and writes `adsorbedMass<specie>` (v2412:
`absorbedMass<specie>`). `cubic`, `limitedCubic` and `limitedCubicV` take
v2606's face value, the cubic through both cells on graded meshes too
(earlier versions' is only on uniform ones), and a gradient in fvSolution's
`cache` is kept on a moving mesh until the points move.

v2606 also changed two gradient results, and VelaCFD follows it on v2606
cases. Its `cellLimited` limiter computes the base gradient in place, which
`iterativeGauss` does not provide, so `cellLimited iterativeGauss linear N k`
is `cellLimited Gauss linear k` (`cellMDLimited` and the face limiters still
iterate). A bare `iterativeGauss` gradient listed in fvSolution `cache` is
updated the same way, so it iterates only the first time it is computed.

v2606's fused incompressible models `incompressibleKOmegaSST` and
`incompressibleKEpsilon` (`libs (fusedTurbulenceModels)`) run as kOmegaSST
and kEpsilon, and `fusedLeastSquares` runs as `leastSquares`: v2606 gives
bit-identical fields for them (pitzDaily_fused).

OpenFOAM 14 cases (`| Version:  14 |` in the banner of `system/controlDict`)
are run with OpenFOAM 13's solver forms: the log says `OpenFOAM 14 case: run
with OpenFOAM 13 forms (controlDict header)` and an approximated notice is
recorded, since results can differ where 14 changed a solver or a default.
OpenFOAM 14's `XiFluid` (rewritten with unburnt and burnt gas thermos) runs
in its OpenFOAM 14 form, so far for laminar flow and RAS with turbulence
off, uHomogeneous and bHomogeneous gases, the unstrained constant laminar
flame speed, uniformConstant or equilibrium Xi and bXiIgnited ignition; other models are refused (see
"XiFluid (OpenFOAM 14)" below). OpenFOAM 14's case syntax is read:

- named dimension sets (`[velocity]`, `[turbulentViscosity]`,
  `[turbulentKineticEnergy]`, `[turbulentEpsilon]`, `[turbulentOmega]`,
  `[dynamicDiffusivity]`, `[heatFluxDensity]`, ...) and scaled units inside
  dimension brackets (`[mm]`, `[rpm]`, `[bar]`, `[kcal/mol]`);
- values with units (`angleOfAttack 0 [deg];`, `mixingLength 5 [mm];`),
  converted to SI as OpenFOAM 13 does, from the first file read on (the
  `controlDict` and what it includes);
- `#print`, `#dump` and `#codeBlock ... #endCodeBlock` (with `#codeInclude`)
  around `#calc` lines; `#calc` results are written at `writePrecision`, as
  OpenFOAM writes them once its Time exists (OpenFOAM 13 cases too);
- `internalField { type zonal; defaultValue ...; zones { ... } }`: the zone
  generators (`box`, `cylinder`, `lookup`, ...) are run on the case mesh;
  the `coded`, `surfaces`, wave and atmospheric field functions are read
  too (below);
- `functionalFixedValue` patches with a `zonal` value (evaluated once, when
  the field is read; written back as `fixedValue`);
- the renamed turbulence inlets `turbulentKineticEnergy`,
  `turbulentEpsilon` and `turbulentOmega` (whose `Cmu` is the condition's
  own, default 0.09, in Foundation cases);
- `diameterModel { type constant; d ...; }` in multiphaseEuler phases;
- model coefficients in a dictionary named by the model (`kEpsilon { C1
  1.5; }`, `localInteraction { ... }`), where OpenFOAM 13 has
  `<model>Coeffs`; regular-expression dictionary names
  (`"plastic|BinghamPlastic"`) are matched too;
- `#include "file"(name=value, ...)`, whose arguments are entries while the
  file is read;
- `int(...)` in `#calc`; `minCellsPerProcessor` for GAMG's
  `nCellsInCoarsestLevel`; a `cutPlane` surface without `planeType`
  (point and normal); `Gauss cubic <gradient>` when that gradient is
  `Gauss linear`; the `turbulentKineticEnergy`, `turbulentEpsilon` and
  `turbulentOmega` source conditions of `massSource`;
- `constant/reactionProperties` and `reactionModel` (OpenFOAM 14's names of
  `combustionProperties` and `combustionModel`). As in OpenFOAM 14, a case
  whose controlDict says version 14 and that still has only
  `combustionProperties` runs without reactions; VelaCFD prints a notice.

Formulas that differ from OpenFOAM 13's and are followed: a reversible
reaction's equilibrium constant has no lower limit, `transonic` runs have no
pressure-gradient flux through patches with fixed velocity and pressure, and
the film pressure of impinging drops is never negative. `cubic` is the cubic
through both cells on graded meshes too, and `timeVaryingMappedFixedValue`
reads the points of a sample time from its own directory where there are any.
Chemistry in a `cellZone` is refused.

OpenFOAM 14's chemistry (`chemistryProperties` without `chemistryType`, the
solver in its own dictionary such as `ode { solver seulex; }`, an optional
`type standard`) is OpenFOAM 13's chemistryModel with the ode solver, and is
run as that; `reduction` (DAC, DRG, DRGEP, PFA, EFA) and `tabulation` (ISAT) are read as in 13.
Gates `foundationChemistry13` (run `of14`) and `foundationIsat` check it
against stored OpenFOAM 14 results.

`waveAlpha` and `waveVelocity` as an `internalField` (the field functions
that replace OpenFOAM 13's setWaves) are read, and so are those conditions
without a `value` entry, which OpenFOAM 14 starts from the cell values.
A `coded` field function (`evaluate #{ ... #}` with `field`, `C`, `t` and
the named dimensions such as `velocity(1, 0, 0)`) is compiled like other
coded entries and evaluated once, on the cells or, as the value of
`functionalFixedValue`, on the patch faces; one with `update` code is
refused. `$name` in coded code is expanded from the dictionary, as
OpenFOAM does. Gates `of14Wave` and `of14CodedField`.

A `fluid` case with PIMPLE `flow off` (OpenFOAM 13/14) solves only the
energy equation on the fluid at rest, like thermoFoam, with the radiation
fvModel corrected first. OpenFOAM 13/14 fvDOM grey diffusive walls take
their incident flux from the rays' `qin` as each ray last set it. A missing
`system/controlDict` is read from `controlDict.orig` when that file has an
OpenFOAM Foundation banner. Gate `of14FlowOffRadiation`.

The `phaseScalarTransport` function object (OpenFOAM 13/14) solves a tracer
within one phase of an incompressibleVoF case, ddt(alpha, s) +
div(alphaPhi, s) - laplacian(alpha_f D_f, s) = 0, with OpenFOAM's
`residualAlpha` stabilisation. It carries the tracer with the phase flux
`alphaPhi.<phase>`; the second phase's flux is `phi - alphaPhi.<phase1>` at
the alpha solve. `diffusivity` is `none`, `constant` (`D`) or `viscosity`
(`alphal` times the mixture viscosity plus `alphat` times nut), and the
product `alpha<Field>` is written beside the tracer. `solveAlphaPhi` and
compressible VoF are refused, and so are case fvModels acting on the tracer.

A `volumeSource` fvModel with `phase` (OpenFOAM 14 incompressibleVoF) injects
that phase: S = V_i/V_zone times `volumetricFlowRate` per cell is a source
of the phase fraction (so the flow is divergent, as with VoFCavitation), of
the p_rgh equation's continuity, of the turbulence equations (their
`sources` entries) and, times the phase's `rho` from
`physicalProperties.<phase>`, of the momentum equation with the `sources`
entry of U. Gate `of14PhaseScalarTransport`.

OpenFOAM 14 `massSource` fvModels with a `phase` in compressibleVoF cases
inject that phase: S_i = V_i/V_zone massFlowRate enters the phase's
continuity error, the alpha equation (alpha2/rho1 S/V), the p_rgh equation
(S/rho_i) and the energy equation (S times the phase's internal energy at
the T `sources` value and the cell pressure, with the work of the injected
velocity under totalInternalEnergy); the mixture momentum, k and epsilon
equations take the fields' `sources` values. T's condition must be
explicit (uniformFixedValue). Gate `of14CompressibleVoFMassSource`.

OpenFOAM 14's `propellerDisk` fvModel (the DTCHullProp tutorial) is an
actuator disk over a cell zone: the thrust and torque follow the
`propellerCurve` table of Kt and Kq at the advance ratio of the zone's
mean normal velocity, corrected once for the disk's induced velocity, and
spread over the cells outside the hub with the radial distribution
r* sqrt(1 - r*). With `adjustment` the rotation speed n follows, after
`startTime`, the balance of the `forces` resistance, `sfc` and the thrust
(limited to `nFraction` of n per step); n is written as `propellerDisk:n`
and read back on a restart, and the force density as
`propellerDisk:force`. The curve must be a `table` (linear, clamped); a
`phase` entry is refused. Gate `of14PropellerDisk`.

The `atmosphericBoundaryLayer` field functions (`internalField` of U, k and
epsilon), the `atmosphericBoundaryLayerVelocity`, `...TurbulentKineticEnergy`
and `...TurbulentEpsilon` inlets and `nutAtmosphericBoundaryLayerWallFunction`
read `constant/atmosphericBoundaryLayerProperties` (`z0` and `zGround` as
constants). The inlets run as OpenFOAM 13's `atmBoundaryLayerInlet*` with
OpenFOAM 14's profile: U from `max(z - zGround + z0, z0)` and, with
`Ulower`, `Ulower` added to U and `kLower`/`epsilonLower` below the ground.
Gate `of14Atmospheric`.

A `surfaces` field function starts from `defaultValue` and, for each
cylinder, sphere or plane in turn, blends the field towards the surface's
`value` by the fraction of each cell inside it (of each face, for a
`functionalFixedValue` patch). The fraction is OpenFOAM 14's: the cell cut
on its edges at the zero level of the points' signed distances to the
surface. Other surface types (box, triSurface) are refused. Gate
`of14SurfacesField`.

Gate `of14CaseSyntax` checks the syntax on a small channel against stored
OpenFOAM 14 results.

## OpenFOAM Foundation (v11+) cases

A Foundation case has no `application` entry; `solver <module>` in
`system/controlDict` selects the physics. `vela -case <dir>` maps the
module to the VelaCFD application that solves the same equations, and
prints the mapping:

| Foundation module | VelaCFD application |
| --- | --- |
| `incompressibleFluid` | `simpleFoam` (ddtSchemes default `steadyState`) or `pimpleFoam` |
| `fluid`, `isothermalFluid` | `buoyantSimpleFoam` / `buoyantPimpleFoam` with `constant/g`, else `rhoSimpleFoam` / `rhoPimpleFoam` |
| `incompressibleVoF` | `interFoam` |
| `compressibleVoF` | `compressibleInterFoam` |
| `incompressibleMultiphaseVoF` | `multiphaseInterFoam` |
| `compressibleMultiphaseVoF` | `compressibleMultiphaseInterFoam` |
| `incompressibleDriftFlux` | `driftFluxFoam` |
| `multicomponentFluid` | `reactingFoam` (hePsiThermo or steady), `rhoReactingBuoyantFoam` (heRhoThermo with `constant/g`), else `rhoReactingFoam`; with the `clouds` fvModel (heRhoThermo, no `p_rgh`) `reactingParcelFoam`, or `simpleReactingParcelFoam` in OpenFOAM 13's steady form for `steadyState` time derivatives |
| `XiFluid` | `XiFoam` |
| `shockFluid` | `rhoCentralFoam` (`rhoCentralDyMFoam` with a dynamicMeshDict `mover`) |
| `multiphaseEuler` | `multiphaseEulerFoam` |
| `incompressibleDenseParticleFluid` | `DPMFoam` |
| `functions` (`subSolver incompressibleFluid`) | `pimpleFoam` running only the function objects (below) |
| `solidDisplacement` | `solidDisplacementFoam` (OpenFOAM 13 form, below) |
| `movingMesh` | `moveDynamicMesh` (OpenFOAM 13 motion rules, below) |

Other modules are refused; `-solver <application>` picks an application
by hand.

`solver functions;` (OpenFOAM 13's functions module, the
pitzDailyScalarTransport tutorial) reads the fields of `subSolver` and
keeps them: no equation of the flow is solved, the mesh still moves
(dynamicMeshDict), only the function objects run, and only what they make
is written (with `uniform/time`). `subSolver incompressibleFluid` is
supported; `subSolverTime` must be the start time. For these cases:

- `#includeFunc scalarTransport(<field>, ...)` expands OpenFOAM 13's
  template (diffusivity viscosity, alphal 1, alphat 1, written at write
  times) with the arguments given.
- Coded function objects execute and write once at the start, as OpenFOAM
  13's functionObject::executeAtStart; `Info` prints scalars at
  writePrecision digits; `max(volField)` / `min(volField)` (cells and
  boundary values, a dimensioned value) and `Time::writeAndEnd()` (through
  `const_cast<Time&>(mesh().time())`) are available.
- Other function object types do not execute at the start yet.
- With `constant/cloudProperties` (the hopperParticles tutorials) the
  case runs as `icoUncoupledKinematicParcelFoam` (with dynamicMeshDict:
  `icoUncoupledKinematicParcelDyMFoam`) with the cloud from
  `#includeModel clouds(...)` (`type fvModel` in system/functions) named
  `cloud`, nu and rho from `constant/physicalProperties`. As OpenFOAM 13,
  the time directory is written before the cloud moves (the cloud written
  at a time is the step before's), injected parcels are located from the
  cell centre tet by tet, collision sub-cycles track over step fractions
  with the full step's tangential overlap, wall directions are normalised
  with DBL_EPSILON and wall faces use face::areaAndCentre centres. On a
  moving mesh the sub-cycles track through the motion by step fraction,
  manualInjection positions are located once in the mesh of the cloud's
  construction (and then move with it), tets move between the mesh's old
  and current cell centres and the last sub-cycle's collisions use
  positions in the current mesh. The velocity keeps the boundary values it
  was read with (a movingWallVelocity wall is not updated as the mesh
  moves), as OpenFOAM 13's module only moves the mesh.

OpenFOAM 13's legacy applications (`legacy/lagrangian` tutorials) have no
`application` entry; run them with `vela -solver dsmcFoam` (or
`dsmcInitialise`, `mdFoam`, `mdEquilibrationFoam`), which then reads the case
as OpenFOAM 13 (mdInitialise still runs as v1912's). mdFoam and
mdEquilibrationFoam read and write the molecules' barycentric coordinates as
`positions` (no `coordinates` file) and match OpenFOAM 13 (gate foundationMd;
both periodicCube tutorials). dsmcFoam and dsmcInitialise match
OpenFOAM 13 parcel for parcel (all four dsmcFoam tutorials in serial; gate
foundationDsmc): its random generator and seeds, the standard normal
distribution on a child generator, `sample() % n` collision candidates,
barycentric points drawn in argument order, new parcels located tet by tet
from the cell centre, numbers read with strtod, track hits below |det A|
machine epsilon skipped, vSmall the smallest normal double, and the
barycentric coordinates written as `positions` (read back too). A
`fieldAverage` function object takes OpenFOAM 13's bare field list
(`fields (rhoN rhoM ...);` with the object's `mean`, `prime2Mean` and
`base`), and `#includeEtc "caseDicts/functions/fields/fieldAverage.cfg"`
needs no OpenFOAM installation. DSMC clouds in decomposed runs are still
refused (the tutorials' Allrun for supersonicCorner and wedge15Ma5 runs on
4 processors).

`foamMultiRun` cases (no `application`, `regionSolvers { <region> fluid |
solid; }` in controlDict; also `compressibleVoF`, `multicomponentFluid` and
`film` regions, below) run as `chtMultiRegionFoam`, or
`chtMultiRegionSimpleFoam` when a fluid region's ddtSchemes default is
`steadyState`; regionSolvers stands in for `constant/regionProperties`.
A transient `multicomponentFluid` region is a fluid region that also
solves its species as OpenFOAM 13 does (one `div(phi,Yi_h)` scheme for the
species and the energy, unity-Lewis diffusion with kappa/Cp, the `Yi`
solver settings; gate foundationMulticomponentRegion, next to a film and a
solid, 1e-11). Such a region in a case with film regions may hold the
`clouds` fvModel (also from `#includeModel clouds`): a `reactingCloud`
that evolves once per time step before the predictors, as OpenFOAM 13's
`clouds::correct`. A coupled cloud (`coupled yes`, explicit source terms)
puts its mass into rhoEqn and the p_rgh equation, its momentum into U, its
species into Yi and its enthalpy into he (semiImplicit schemes are refused
in a region). Its `surfaceFilmModel cloudFilmTransfer` with the film
region's `filmCloudTransfer` fvModel puts the parcels that hit the film
patch into the film (interactionType `absorb` or `bounce`): mass,
momentum relative to the wall velocity (its film-normal part enters the
film pressure) and the liquid's sensible enthalpy, per face over the face
area, VbyA and the time step, in the alpha, U and he equations of the
film. `reactingLookupTableInjection` follows OpenFOAM 13's injection
(`randomise` draws the injector from the cloud's generator). Gate
foundationFilmClouds, 1e-11. The film's `ejection` model `dripping`
(`drippingCoeffs`: `deltaStable`, `minParticlesPerParcel`,
`parcelDistribution` `fixedValue` or `RosinRammler`) sheds the film above
`deltaStable` where it hangs under its wall, as implicit sinks in alpha,
U and he, and the cloud injects that mass as parcels at the film surface
in the next time step (same gate, a hanging film). interactionType
`splashBai` splashes as OpenFOAM 13 does: its draws come from the cloud's
generator (the one that picks the injectors), its tangent directions from
the face normal alone, and the step's parcels are all injected before they
move (same gate). The other ejection models are not supported yet.
multiRegion/film hotBoxes, splashPanel, cylinder and cylinderDripping match
OpenFOAM 13 with tight solver tolerances (splashPanel's injector sits on cell edges, where the
tracking's ties leave its parcels 1e-6 apart; moved off them they agree to
1e-12). A film's symmetry planes take OpenFOAM 13's constraint: zero snGrad
of p, rho and alpha, and `rAU*H()` without its normal part. OpenFOAM 13's
`mappedExtrudedWall` is a wall (wall functions, wall distance). The film's
gradients take the selected scheme: `filmGauss` or plain `Gauss` (as the
cylinder tutorials).
Transient cases of fluid, multicomponentFluid and solid regions follow
OpenFOAM 13's foamMultiRun order: every region's predictors (the solid
energy before the gas pressure), then the pressure correctors, with alphat
set at the start of each iteration. The gas walls' kappaEff takes the
thermo's stored kappa and Cp (set when the thermo was last corrected). The
energy equation updates the coupled wall temperatures before the
`radiation` fvModel solves G (gate foundationReverseBurner: a coarse
multiRegion/CHT/reverseBurner, burning, 1e-8).

Steady cases (`steadyState` ddt) run OpenFOAM 13's PIMPLE loop in SIMPLE
mode, in `foamMultiRun` and in single-region `fluid` cases with gravity:
one outer iteration of the same stages, `nCorrectors` pressure correctors
(default 1), alphat predicted from the previous nut, rho = thermo rho
relaxed (field `rho`) before the corrector, the closed-volume mass
correction from the thermo's stored density, the pressure reference only
for an incompressible gas, and K and the pressure work as in transient
runs. Enthalpy and internal energy include OpenFOAM 13's equation-of-state departures
(`rhoConst`, `Boussinesq`, `incompressiblePerfectGas`, `perfectFluid`,
...), `compressible::alphatJayatillekeWallFunction` uses OpenFOAM 13's
form, and `compressible::thermalBaffle1D<eConstSolidThermoPhysics>` (and
`ePowerSolidThermoPhysics`) baffles take the solid's kappa only, finding
the other side from the patch mapping when `samplePatch` is not given
(`baffleActivated false` is refused). For a compressible gas in a closed
room, OpenFOAM 13 sets no pressure reference, so its pressure level is
arbitrary and only the flow can be compared (buoyantCavity,
hotRadiationRoom). Regions that overlap in space (multiRegion/CHT/
heatExchanger) couple through OpenFOAM 13's `interRegionHeatTransfer`
(`interpolationMethod intersection`, `heatTransferCoefficientModel
constant` with a uniform `htc` or constant/htc, `Av`/`AoV` uniform or a
constant/ field; the weights are the overlap over each cell's volume, not
normalised, and the master's htc*Av is scaled by its cell's overlapped
fraction) and `interRegionPorosityForce` (DarcyForchheimer over the
overlapped cells, scaled by the overlapped fraction). Other heat transfer
coefficient models and interpolation methods are refused. Gate
foundationSteadyHeatTransfer: a coarse hotRoomBoussinesqSteady,
circuitBoardCooling and heatExchanger, 1e-8.


Chemistry in an OpenFOAM 13 case runs OpenFOAM 13's `chemistryModel`,
which differs from v1912's: it integrates the mass fractions (not the
molar concentrations) from the old-time Y, T and p, with the jacobian of
the mass-fraction system (`jacobian fast` or `exact`), and the reaction
rates are rho0 (Y - Y0)/deltaT with the solver's old-time density. There
is no `Treact` and no `equilibriumRateLimiter` (both ignored with a
notice), the chemistry is integrated once per time step, the chemical
time scale of PaSR is OpenFOAM 13's (rate-weighted over the forward and
reverse rates), PaSR's nuEff takes the thermo's density, the kappa field is
written as `PaSR:kappa` and Qdot is not written. The jacobian is OpenFOAM
13's full one, over the mass fractions, the temperature and the pressure,
with the derivatives of every rate constant in temperature and, for
third-body rates, in the concentrations (the fall-off and chemically
activated rates differentiate only their k0 or kInf factor, as OpenFOAM 13
does). The rates are evaluated at the temperature clipped to each
reaction's `Tlow`/`Thigh` (default: the reactions file's `Tlow` 0 and
`Thigh` 1/DBL_EPSILON); the jacobian uses the unclipped temperature, as
OpenFOAM 13 does. Chemically activated rates read `k0`, `kInf`, `F` and
`thirdBodyEfficiencies` sub-dictionaries. Supported yet: the
`EulerImplicit` solver and `ode` with `seulex`, `Rosenbrock12`, `Rosenbrock23`,
`Rosenbrock34`, `rodas23`, `rodas34`, `SIBS`, `EulerSI`, `Euler`, `Trapezoid`, `RKCK45`, `RKF45` or `RKDP45` (absTol default DBL_EPSILON), every rate form but LangmuirHinshelwood, perfect gas species
(gate foundationChemistry13). A `reduction` dictionary with method `DAC`
or `DRG`, `DRGEP`, `PFA` or `EFA` reduces the mechanism per cell as OpenFOAM 13 does (the
rates at the clipped temperature, the inactive species' mass fractions held
fixed in the reduced system, species without a field file inactive until
the reduction first keeps them), and a `tabulation` dictionary with method
`ISAT` tabulates (Y, T, p, deltaT) with VelaCFD's own ISAT and OpenFOAM
13's mapping gradient (I - deltaT J)^-1 with zero T and p rows (maxNLeafs
required). The table takes the same decision as OpenFOAM's in every cell
(add, grow or retrieve), so the fields agree to round-off as without a
table: see [combustion.md](combustion.md#the-isat-table);
gate `foundationIsat`. `MRURetrieve true` is refused, and the statistics
files of `log` are not written (a notice says so).
EulerImplicit's step follows the fastest-consumed specie, often one near
1e-16, so after a few steps results can differ from OpenFOAM 13 by
round-off amplified to about 1e-7, and seulex's step and order choices
can flip after a few steps, moving the radicals by about its tolerance;
OpenFOAM 13 itself does the same under a 1e-14 perturbation. Cases that
need v1912's chemistry set `VELA_V1912_FORMS`.
Other region modules are refused. In such a case:

- A solid's `constant/<region>/physicalProperties` with `thermoType
  constSolidThermo` and uniform `rho`, `Cv`, `kappa` runs as v1912's
  `heSolidThermo` (`constIso`, `hConst` with `Cp = Cv`, `rhoConst`). A
  solid needs no `0/<region>/p` file (it gets 1e5, not written).
- `coupledTemperature` is v1912's
  `compressible::turbulentTemperatureRadCoupledMixed` (each side's kappa
  from its own model, no radiative fluxes).
- `constant/<region>/thermophysicalTransport`: `eddyDiffusivity` (and
  `unityLewisEddyDiffusivity`) with `Prt` (default 0.85; v1912's default is
  1; a case that still has `turbulenceProperties` and no
  `thermophysicalTransport` keeps v1912's), `nonUnityLewisEddyDiffusivity`
  (`Prt` and `Sct`: the species diffuse with kappa/Cp + (Prt/Sct) alphat
  and the heat flux carries their enthalpies) and the laminar
  `Fourier`/`unityLewisFourier`; other models are refused. `eddyDiffusivity`,
  `Fourier` and `nonUnityLewisEddyDiffusivity` take OpenFOAM 13's heat flux
  in T (`-fvc::laplacian(kappaEff, T)` with an implicit
  `laplacianCorrection(alphaEff, he)`); the unity-Lewis models keep
  `fvm::laplacian(alphaEff, he)`. Isotropic solid regions take the same
  form in T (`-fvc::laplacian(kappa, T) - fvm::laplacianCorrection(kappa/Cv,
  e)`), so on non-orthogonal cells the explicit correction sees the wall
  temperatures just evaluated (gate foundationCoolingCylinder2D; the
  shellAndTubeHeatExchanger tutorial matches OpenFOAM 13 to 3e-8).
- OpenFOAM 13's membrane conditions (multicomponentFluid `membrane`):
  `semiPermeableBaffleMassFraction` on a `mappedWall` baffle pair
  (`neighbourPatch`; `c` and `property massFraction`, other properties are
  refused) carries the specie flux
  magSf/(1/c + 1/(DEff deltaCoeffs) + 1/(DEff deltaCoeffs)_nbr)
  (Yc - Yc_nbr), computed once per step; `specieTransferVelocity` gives the
  summed flux to the normal velocity, and `specieTransferTemperature` sets
  the energy's coefficients from the specie enthalpy fluxes and the
  `nonUnityLewisEddyDiffusivity` heat flux (other models are refused). As
  OpenFOAM 13, the conditions of the species that are not solved (the
  inert one) are evaluated every step.
- `externalTemperature` walls (`h` and `Ta`, `q`, `Q`, `emissivity`,
  `thicknessLayers`/`kappaLayers`, `relaxation`, `qr`/`qrRelaxation`)
  with OpenFOAM 13's coefficients; the mixed coefficients are not written.
- The `fixedTemperature` fvConstraint's `fraction` (a Function1 of time)
  moves the zone that fraction of the way to the temperature each step, as
  OpenFOAM 13's setValues does (Euler or steadyState energy, not
  under-relaxed).
- `constant/<region>/pRef`: p = p_rgh + rho gh + pRef (v1912 has no offset,
  so p_rgh carries the level there); gravity in `constant/<region>/g` when
  there is no `constant/g`.
- A transient fluid region without `p_rgh` is not buoyant, as in OpenFOAM
  13: it solves p with the single-region fluid's momentum and pressure
  equations, ignores g and writes no p_rgh (gate
  foundationNonBuoyantRegion, 1e-10).
- The `heatSource` fvModel (`q` per volume, or `Q` in total) is a
  scalarSemiImplicitSource on the region's energy; fvModels of a region
  that VelaCFD does not translate are refused.
- The pressure work `div(phi,(p|rho))` (Foundation's div(phi, p/rho)) is
  run as v1912's `div(phiv,p)` with the same scheme, reported as an
  approximation.
- Solid energy solver settings and relaxation factors `e`/`eFinal` are
  used for v1912's `h`.

Foundation files that are read:

- `constant/physicalProperties` in place of `transportProperties`
  (`viscosityModel constant; nu ...`) and of `thermophysicalProperties`
  (including `hf` for the formation enthalpy; `hConst`/`eConst` with the
  standard reference only).
- `mixture multicomponentMixture` (mass-fraction mixing of the
  coefficients) is v1912's `multiComponentMixture`, with `defaultSpecie` as
  its `inertSpecie`. `coefficientWilkeMulticomponentMixture` (Wilke's
  viscosity mixing) has no v1912 equivalent and is refused.
- `const`/`eConst`/`Boussinesq` with internal energy (v1912 builds
  Boussinesq with `hConst` only): e = Cv (T - Tref), Cp = Cv, as the
  Foundation defines it.
- Steady runs of the `fluid` module: `div(phi,K)` and `div(phi,(p|rho))`
  become v1912's single `div(phi,Ekp)` (the `div(phi,K)` scheme; a notice
  when the two schemes differ), and `PIMPLE/nCorrectors` above 1 is a
  notice (v1912's SIMPLE corrects once per iteration; the converged
  solution is the same).
- `radiationProperties` with the short model names (`absorptionEmissionModel
  constant` and `constantCoeffs`, also greyMean (without v1912's `EhrrCoeff` term),
  greyMeanCombustion, wideBand, multiBand, binary,
  cloud; `scatterModel constant`/`cloud`), and the wall emissivity in the
  radiation field's condition (`MarshakRadiation` or
  `greyDiffusiveRadiation` with `emissivityMode lookup; emissivity uniform
  e;`) in place of `boundaryRadiationProperties`.
- A `libs` list inside `system/functions`.
- `constant/momentumTransport` in place of `turbulenceProperties`
  (`model`, and `viscosityModel Newtonian`; generalised-Newtonian laminar
  models are refused).
- `system/functions`, used when the controlDict has no `functions` entry.
  `#includeFunc` lines (one line, or an argument list over several lines)
  are expanded as described under the `fieldAverage` entry below.
- `system/setFieldsDict` in the Foundation form: `defaultValues { field
  value; }` and `zones { name { type box | sphere | cylinder | lookup;
  zoneType cell | face; ...; values { field value; } } }`, read by
  `vela setFields`.
- A transient compressible run of a closed domain needs no pressure
  reference (Foundation's rule; v1912 asks for `pRefCell`/`pRefPoint`).
- Values with units, `nu 0.1 [cm^2/s]`, `omega 1500 [rpm]`, `p 1 [bar]`:
  the value is converted to SI (prefixes k, M, G, c, m, u, n; also `l`,
  `bar`, `atm`, `min`, `h`, `hr`, `rpm`, `deg`, `%`, `cal`, `cSt`, `cP`;
  moles in kmol, so `mol` is 1e-3, as OpenFOAM's unit table has it). A
  unit Vela does not know (`CAD`) leaves the entry as written, and reading
  it then fails. Arrhenius rates take `Ea` (per kmol) in place of `Ta`:
  Ta = Ea/RR.
- Steady runs with their controls in `PIMPLE` (no `SIMPLE` dictionary).
- `fvModels` and `fvConstraints` (constant/ or system/): `semiImplicitSource`
  (`sources`; its implicit part as OpenFOAM 13, a sink implicit and a
  growth explicit, the reverse of v1912), `meanVelocityForce`, `limitTemperature` and `limitMag` (on `U`) become the
  equivalent fvOptions (`cellZone all | <zone>`, `cellSet`, `points`
  selections), `limitPressure` becomes the `pMin`/`pMax`(`Factor`) controls,
  and `radiation` is the radiation model of `constant/radiationProperties`.
  `buoyancyForce`, `porosityForce`, `actuationDisk` (with each cell's
  density, as Foundation), `rotorDisk` (`omega`), `phaseLimitStabilisation`,
  and the constraints `fixedTemperature` and `fixedValue` become their v1912
  fvOptions. A `cellZone { type ...; }` zone generator selects cells:
  `box`, `sphere` (cells on the surface included), `cylinder`,
  `containsPoints`, `lookup`, with `select inside|outside`. `massSource`
  (with the fields' `sources` conditions: uniformInletOutlet,
  uniformFixedValue, internal, turbulentIntensityKineticEnergy,
  turbulentMixingLength*, and the energy of the source temperature and
  mass fractions) is supported in multicomponentFluid cases with clouds, as
  OpenFOAM 13 applies it. In incompressibleFluid: `volumeSource`,
  `volumeBlockage` (`volumeFractionSource`, alpha.<volumePhase> in
  constant/), and `OUForce` (the random forcing of a periodic box whose
  cells per direction are powers of 2, with its `graphs/<time>/Ek.xy`
  spectrum; host-side, so meant for small boxes such as boxTurb16), all
  matching OpenFOAM 13 to round-off. In incompressibleVoF:
  `VoFTurbulenceDamping` (kEpsilon/kOmegaSST, `delta`, near-interface
  damping as OpenFOAM 13). In the single-phase compressible solvers
  (`fluid`): `volumeBlockage` (momentum, energy with kappaEff/Cpv, and the
  continuity and pressure equations) and `solidThermalEquilibrium` (solid
  heat capacity from `physicalProperties.<solidPhase>`, rhoConst; Euler).
  In multicomponentFluid: `zeroDimensionalFixedPressure` (the fvModel and
  fvConstraint pair on a mesh whose patches are all empty: the pressure
  follows the constraint's `pressure` Function1 through a mass source,
  written as `zeroDimensionalFixedPressure:source`), matching OpenFOAM 13 to
  round-off. Other types are refused.
- Compressible Foundation cases use OpenFOAM 13's own discretisation of
  the viscous stress (`div(rho nuEff dev2(T(grad U)))` with nuEff from the
  thermo density) and of the internal-energy pressure work
  (`div(phi, p/rho)`, scheme `div(phi,(p|rho))`), matching OpenFOAM 13 to
  round-off on a laminar `fluid` channel (gate `foundationBlockedChannel`).
  Their RAS models (kEpsilon, kOmegaSST) take OpenFOAM 13's forms as in
  incompressible cases, alphat is set from nut at the start of each PIMPLE
  iteration, and without `constant/thermophysicalTransport` the turbulent
  Prandtl number is 1 (OpenFOAM 13's default unityLewisEddyDiffusivity);
  gate `foundationFluidRAS`. With internal energy they also follow
  OpenFOAM 13 where it differs from v1912: the effective diffusivity is
  kappa/Cpv + alphat (v1912 scales alphat by Cp/Cv too), the pressure
  corrector keeps the density from the continuity equation instead of
  resetting it to the thermo density, and the turbulence model's laminar
  viscosity is mu over the thermo density psi*p; a supersonic prism
  matches OpenFOAM 13 to round-off (gate `foundationPrism`).
  The environment variable `VELA_V1912_FORMS` selects v1912's forms
  instead (used by gates that compare a Foundation layout with v1912).
- OpenFOAM v2012+ fvOptions `selectionMode geometric` (topoSet sources in
  `selection`, short names such as `box` and `cylinder`, actions `use`,
  `add`, `subtract`, `subset`, `invert`, `ignore`): box, rotated box, sphere
  and cylinder sources can move with a `solidBodyMotionFunction`; the cells
  are selected again each time step, as v2412.
- Incompressible cases with RAS turbulence follow OpenFOAM 13 rather than
  v1912: the viscous-stress form, kEpsilon (epsilon source and bound),
  kOmegaSST (omega bounds, nut from the F23 of before the solves), the
  epsilon and omega wall functions (laminar or log-law by yPlus, not
  blended by default, wall cells area-averaged), the meshWave wall distance
  with its wall-face correction (`nCorrectors`, default 2) and zero
  gradient on the other patches, `nutMaxCoeff` (RAS dictionary, default
  1e5), and the face-centre formula. Other RAS models keep v1912's forms;
  compressible Foundation cases keep v1912's turbulence forms throughout.
- LES (kEqn, dynamicKEqn, WALE) in Foundation cases uses OpenFOAM 13's
  small (machine epsilon) and vSmall (least normal double), the default
  kMin of small, and its `bound()`, which also forces every patch value,
  fixed values included, from the clipped cells. `turbulentInlet` draws
  from OpenFOAM 13's random generator. dynamicKEqn's dynamic Ce amplifies
  round-off by about 100 times a step where its KK sits at the floor, so a
  `limitedLinear` convection of k can drift from OpenFOAM 13 near a step
  lip after a few steps; with `linear` it matches.
- `flowRateInletVelocity` `profile` (`laminarBL`, `turbulentBL`, or a
  Function1 of the normalised wall distance) with `meanVelocity`, as
  OpenFOAM 13.
- VoF cases (`incompressibleVoF`, `incompressibleMultiphaseVoF`,
  `incompressibleDriftFlux`): `constant/phaseProperties` (`phases`,
  `sigma`/`sigmas`, drift-flux models) with one
  `constant/physicalProperties.<phase>` per phase, in place of
  `transportProperties`. In `incompressibleVoF` the first step's old
  density is the density of its first momentum equation, kept by the later
  outer correctors (OpenFOAM 13 does not store it at start-up), and
  Crank-Nicolson ddt0 fields advance once per time step (gate of13Waves).
  In `incompressibleVoF` (as in `compressibleVoF`)
  `div(phi,alpha) Gauss interfaceCompression <scheme> <c>` is OpenFOAM
  13's own: the `<scheme>` face value plus c sign(phi) a(1-a) along the
  interface normal, clipped to [0, 1]. In the other VoF modules it runs as
  v1912's `<scheme>` flux plus its compression flux with `cAlpha <c>`
  (`div(phirb,alpha) Gauss linear`), reported as an approximation; a
  plain scheme or `noInterfaceCompression` is `cAlpha 0`.
  The alpha controls `nCorrectors`, `nSubCycles` (default 1) and `MULES {
  nIter; extremaCoeff; }` are v1912's `nAlphaCorr`, `nAlphaSubCycles`,
  `nLimiterIter` and `extremaCoeff`; MULES `tolerance` is not used (a
  notice). In `incompressibleMultiphaseVoF` the sub-cycles may be a
  Function1 of the interface Courant number (`nSubCycles polynomial
  (0 2);`, ceil of its value each step, as OpenFOAM 13), every phase is
  limited by OpenFOAM 13's MULES limiter with the controls of the alpha
  solver, and the turbulence model is not validated at the start (the
  first step uses `0/nut` as read): the damBreak4phase tutorial matches
  OpenFOAM 13 to 1e-12 with tight solver tolerances (gate
  `foundationMultiphaseVoF`). `alphaContactAngle` with
  `contactAngleProperties { <phase> { theta0 ...; } }` is read.
- `incompressibleDriftFlux` runs OpenFOAM 13's own algorithm, not
  driftFluxFoam's: the twoPhaseSolver alpha predictor and MULES limiter
  (`MULESCorr`, `globalBounds`), the drift flux added to the high-order alpha
  flux only, an implicit `<alpha>Diffusion` solve, the drift velocity
  `Vc (rhoc/rho) f(alpha) (g - U & grad(U))` formed after the alpha
  equation, and the initial flux correction (`pcorr`, no `pcorrFinal`
  needed). Fixed-value, slip and `MRFnoSlip` walls keep a zero drift
  velocity. `packingDispersionModel` other than `none` is refused. Gate
  `foundationDriftFlux`; the three tutorials match OpenFOAM 13 to round-off
  (mixerVessel2DMRF with k-epsilon keeps the small wall-cell epsilon gap of
  every Foundation solver with MRF).
- `incompressibleDenseParticleFluid` runs OpenFOAM 13's own coupling, not
  DPMFoam's: the drag force and coefficient fields `Fd`/`Dc`, the particle
  flux `phid` in the momentum predictor and the pressure equation, the
  split viscous stress, and the turbulence model of the module (DPMFoam
  leaves it out). MPPIC clouds move as OpenFOAM 13: a predictor copy of the
  cloud moves first (its sources, fates and cloud functions are dropped),
  then the packing and damping corrections (implicit packing from the
  fraction before the predictor), the corrector move and the stochastic
  isotropy with the cloud's own random generator. The `volumeFraction`,
  `massFlux`, `numberFlux` and `volumeFlux` cloud functions write
  `<cloud>:alpha` and the per-face flux of the last step. Gate
  `foundationDense`; the five tutorials match OpenFOAM 13 (round-off in the
  fluid; parcels of the 3-D cases drift apart chaotically after many steps).
- `div(phi,alpha) Gauss MPLIC` and `Gauss PLIC <scheme>` (incompressibleVoF,
  compressibleVoF): in each
  interface cell the point-interpolated phase fraction is cut by the
  iso-surface whose submerged volume matches the cell's (a cubic fit over
  the cell's point values; PLIC a single cut, MPLIC also multiple cuts and
  a tetrahedral fallback), and the cell's outflow faces take the submerged
  fraction of their area; the other faces keep upwind (MPLIC) or
  `<scheme>`'s values. OpenFOAM 13's quirks are kept so the results agree to
  round-off (gate `foundationPlic`, 1e-14). On moving meshes the cells are
  cut in the moved geometry (rotating tank in the gate). Serial only, and
  cyclic patches are refused; the
  velocity-weighted `MPLICU`/`PLICU` are refused. The schemes branch on
  round-off-level tests, so OpenFOAM 13 compared with itself drifts:
  damBreak3D (refiner, 10 steps) differs by 1.7e-2 in U between pressure
  tolerances 1e-14 and 1e-15; Vela matches its first 4 steps to 1e-12.
- `compressibleMultiphaseVoF` reads `constant/phaseProperties` (`phases`,
  `sigmas`) with one `constant/physicalProperties.<phase>` thermophysical
  dictionary per phase (no `pMin`), and follows OpenFOAM 13 where it
  differs from v1912's `compressibleMultiphaseInterFoam`: the mixture
  density is sum_i alpha_i rho_i, formed after the alpha step, the
  temperature equation and each pressure corrector (no continuity solve);
  ddt(rho) + div(rhoPhi) enters the momentum and temperature equations as
  `-Sp(contErr)`; the mixture viscosity follows the new phase fractions;
  the phase fractions get the drift correction alpha += alpha (1 - sum);
  the compressibility schemes are `div(phi,rho.<phase>)` (falling back to
  `div(phi,rho)`); the turbulence model is not validated at the start; the
  dilatation rates are read and written as `vDot.<phase>` (cell values
  only). damBreak4phaseLaminar matches OpenFOAM 13 to 1e-9 over 10 steps
  with tight tolerances (gate `foundationCompressibleMultiphaseVoF`). Each
  phase's dilatation is switched on pos0(alpha), so a phase absent from a
  cell adds or drops a source on the sign of a round-off residue (down to
  1e-60), which the two codes do not always share: runs drift apart from
  the first such flip.
- `surfaceFieldValue` with `patch <name>` (or `faceZone <name>`) and no
  `regionType`.
- `CrankNicolson ocCoeff { ... }` (a time-varying off-centring Function1,
  also valid in v1912) is refused: give the coefficient as a number.
- PIMPLE controls as OpenFOAM 13: `outerCorrectorResidualControl` (per
  field `tolerance` and `relTol` on the first solve of each outer iteration)
  ends the outer loop after one more, final, iteration; `simpleRho` is
  v1912's `SIMPLErho`; on the final iteration a relaxation factor without a
  `<name>Final` entry (or a `default`) keeps `<name>`'s value (v1912 does not
  relax). The compressible `fluid` corrector starts from the relaxed
  thermodynamic density and takes it again after the pressure solution only
  with `simpleRho` or when `limitPressure` clipped the pressure.
- `fanPressureJump` (a `fanCurve` of the volumetric flow rate, or a
  `jumpTable` of the face velocity; `reverse`).
- `prghCyclicPressure` (p_rgh on a cyclic pair along gravity, as the
  incompressibleVoF trayedPipe tutorial): each side has its own jump,
  recomputed from the pressure solution whenever the p_rgh equation is built,
  with the owner patch's `rho` and `rhoInf`. Serial runs only.

The Foundation modules' numerics differ from v1912 in places (they are a
rewrite), so a Foundation case run by VelaCFD gives v1912's answer for its
settings, which may differ slightly from the Foundation release's own.

### Where turbulence coefficients and schemes are looked up

OpenFOAM 13 builds a model's base class under the base's own name, so a
coefficient the base reads is not taken from `<model>Coeffs`:

| Coefficient | OpenFOAM 13 reads it from | OpenFOAM 14 |
| --- | --- | --- |
| LES `Ck`, `Ce` (`Ce` only for kEqn and WALE) | `LESCoeffs`, else `LES` | the model's own |
| all k-omega SST coefficients | `RASCoeffs`/`LESCoeffs`, else `RAS`/`LES` | the model's own; for kOmegaSSTLM and kOmegaSSTSAS from `kOmegaSST`, `kOmegaSSTCoeffs`, else `RAS` |
| buoyantKEpsilon's k-epsilon coefficients | `kEpsilonCoeffs`, else `RAS` | the model's own |
| SpalartAllmarasDDES and IDDES | `SpalartAllmarasDESCoeffs`, else `LES` | `SpalartAllmarasDES`, `SpalartAllmarasDESCoeffs`, else `LES` |
| `Prt` of nonUnityLewisEddyDiffusivity | `unityLewisEddyDiffusivityCoeffs` | the model's own |

A coefficient written where the version does not read it is reported as
ignored.

Both versions interpolate the viscosity before they build the viscous term,
so its scheme is called `laplacian(interpolate(nuEff),U)` (times rho in
compressible modules) and the scheme's own interpolation has no effect. The
species' is `laplacian(DEff,Yi)`, and SIMPLEC's pressure term in
compressible modules `laplacian(rhoRAtUf,p)`.

### compressibleVoF (OpenFOAM 13)

A Foundation `compressibleVoF` case (`constant/phaseProperties` with
`phases (water air)`, `constant/physicalProperties.<phase>`,
`constant/pRef`) runs with OpenFOAM 13's own numerics rather than v1912's
compressibleInterFoam, and matches OpenFOAM 13 to 1e-9 or better:

- MULES controls from the `MULES` dictionary of the alpha solver, OpenFOAM
  13's limiter iteration and corrector, and the `interfaceCompression`
  scheme (`div(phi,alpha) Gauss interfaceCompression vanLeer 1`).
- The temperature equation in OpenFOAM 13's form (heat-capacity-weighted,
  with the kinetic-energy terms when `totalInternalEnergy` is on, the
  default), and the viscous stress with the viscosity and the velocity
  gradient interpolated separately.
- fvConstraints `bound` on `p` (minimum and maximum), applied in OpenFOAM
  13's order: the flux is corrected before the bound, the velocity after.
- `properties liquid` thermophysics (`mixture { H2O; }`, NSRDS density,
  heat capacity, viscosity and conductivity, enthalpy relative to 298.15 K)
  and surface tension `sigma { type liquidProperties; phase water; }`.
- fvModels `compressible::VoFCavitation` with the `Kunz`, `Merkle` and
  `SchnerrSauer` models (constant `pSat`), with each cell's phase
  densities: its terms in the phase-fraction, pressure and continuity
  equations. eConst/hConst energies then use OpenFOAM 13's reference
  `Tref` = 298.15 K (v1912: Cv T), which sets the energy carried by the
  transferred mass.
- fvModels `compressible::VoFTurbulenceDamping` (interface turbulence
  damping of a mixture `kEpsilon` or `kOmega` model): the epsilon or omega
  equation gains the interface fraction times `C2` (`beta/betaStar^2`)
  `(alpha1 rho1 nu1^2 + alpha2 rho2 nu2^2) [k] / delta^4`, nu of each
  phase's thermo. Per-phase turbulence (`phase`) is refused.
- fvModels `porosityForce` (`DarcyForchheimer` and the other porosity
  models): in the momentum equation the resistance takes the mixture
  density and dynamic viscosity `alpha1 mu1 + alpha2 mu2`, and the
  temperature equation takes the work of the force, `-U & (source & U)`,
  as OpenFOAM 13 does with `totalInternalEnergy`.
- OpenFOAM 13's adjustable time step (the first step is `deltaT` capped by
  `maxDeltaT`, growth at most 1.2 per step) and its Avogadro number
  (6.02214e23; v1912 uses 6.0221417930e23, so gas constants differ by
  3e-7 in every Foundation case).
- Moving meshes (`constant/dynamicMeshDict` with a `mover`): the
  equations keep their static forms with the mesh's old volumes and the
  mesh flux (`+ div(meshPhi) alpha` in each phase's compressibility, the
  absolute flux in the energy equation). A rocking tank and the
  sloshingTank2D tutorial match OpenFOAM 13 to 1e-9. `correctPhi` solves
  OpenFOAM 13's compressible pcorr equation (`ddt(psiByRho, pcorr)`, the
  previous step's `rAU`, the divergence of the step's start) but still
  differs from OpenFOAM 13 by about 5e-9 per step. A `noSlip` wall that
  moves with the mesh takes the mesh's normal velocity, as OpenFOAM 13's
  (the rocking tank with `noSlip` walls matches to 5e-10).
- With turbulence, each phase's conductivity gains `rho Cp nut` (OpenFOAM
  13's compressibleVoF transport model; there is no `alphat` field).
- `prghEntrainmentPressure` (the entrainment total pressure under
  `p_rgh`) and solid-body `rotatingMotion` with a `scale` omega whose scale
  or value is constant (OpenFOAM 13 integrates those; v1912 cannot).
- With two incompressible phases (`rhoConst`, `incompressiblePerfectGas`,
  `icoPolynomial`, `Boussinesq` or `liquid`) and no fvModel adding to a
  phase density, the phase-fraction equation has no sources and no
  divergence term, as OpenFOAM 13's `compressibleVoF::divergent()`.
- In every Foundation case these equations of state carry the flow work in
  the enthalpy as OpenFOAM 13 does (`h = ... + p/rho`; `(p - pRef)/rho` for
  incompressiblePerfectGas, `p/rho - Pstd/rho(Pstd)` for perfectFluid), so
  `e = h - p/rho` holds no pressure term (v1912's departure is 0).
- `compressibleVoF` regions of `foamMultiRun` (multiRegion/CHT/
  VoFcoolingCylinder2D): the region runs by the module's stages in
  foamMultiRun's order (all regions' phase fractions, momentum, the
  temperatures `nEnergyCorrectors` times, the pressure correctors), and
  `coupledTemperature` walls see `kappaEff = sum alpha_i (kappa_i + rho_i
  Cp_i nut)`. Static meshes, serial. VoFcoolingCylinder2D matches OpenFOAM
  13 to 1e-8 over 5 ms (adjustable time step, tight tolerances); gate
  foundationVoFRegion. Function objects of a multi-region case still run
  only as before (scalarTransport, externalCoupled).
- `simulationType twoPhaseTransport` (the compressibleVoF climbingRod
  tutorial): each phase reads `constant/momentumTransport.<phase>` and is
  laminar `Stokes` (OpenFOAM 13's interpolated `alpha rho nu`) or
  `Maxwell` (`sigma.<phase>` transported with `alphaRhoPhi.<phase>`), with
  the `phaseLimitStabilisation` fvModel. Static meshes only. Matches
  OpenFOAM 13 to ~1e-9 over 10 steps. On the tutorial's open top with no
  flow, the sign of a ~1e-16 face flux picks the
  `pressureInletOutletVelocity` condition, so the two codes part there
  at the second step; with a closed lid they agree to 2e-8. The temperature
  in cells with a nearly empty phase differs by up to ~1e-8 relative, with
  or without this model.

Other Foundation modules keep v1912's viscous stress form; with a variable
turbulent viscosity OpenFOAM 13's form changes the velocity by up to a few
per cent over a handful of steps.

### shockFluid (OpenFOAM 13)

A Foundation `shockFluid` case runs VelaCFD's rhoCentralFoam with OpenFOAM
13's forms (checked to 1e-12 against OpenFOAM 13 on the obliqueShock,
shockTube, forwardStep and LadenburgJet60psi tutorials):

- `PIMPLE { nOuterCorrectors N; }`: each outer corrector rebuilds the
  central fluxes from the latest fields and solves again from the old time
  level (OpenFOAM 13's shockTube uses 2).
- The time step from the Courant number of the fluxes built last (the
  previous step's), growing by at most `deltaTFactor` (1.2) per step.
- OpenFOAM 13 creates the old time of the kinetic energy K lazily, so the
  first step of a run takes K_0 = the new K (v1912 uses the true K_0).
- rho*U is rebuilt from rho and U for the fluxes (v1912 keeps the boundary
  values of its rhoU solve); the viscous stress is interpolate(rho nuEff)
  times interpolate(dev2(T(grad(U)))), with nu = mu/(psi p) and the density
  of the continuity solve; alphat is set when the transport is predicted.
- OpenFOAM 13 names the thermo fields `psi` and `mu` (waveTransmissive
  and totalPressure defaults); `transportCorrectionFinal` is read as
  v1912's `turbOnFinalIterOnly`; `Pr` under `sutherland` and `nut` in alphat
  wall functions are read and unused, as in OpenFOAM 13.
- On a moving mesh (a `mover`, OpenFOAM 13's movingCone): the time step
  comes from the fluxes of the previous step (built after its motion) and
  is set before the mesh moves; the move evaluates no field, so a moving
  wall keeps its values until U is next solved (v1912 corrects U on the
  move); UEqn and EEqn are relaxed whenever a factor is given, also 1,
  which still makes the matrix diagonally dominant (it matters on wedge
  meshes). The meshToMesh topology changer swaps meshes as below.
- With `VELA_V1912_FORMS=1` the v1912 rhoCentralFoam forms are kept.

### solidDisplacement (OpenFOAM 13)

A Foundation `solidDisplacement` case (the solidDisplacement/plateHole and
beamEndLoad tutorials) runs VelaCFD's solidDisplacementFoam with OpenFOAM
13's inputs and step:

- `constant/physicalProperties` holds `rho`, `E`, `nu`, `Cv`, `kappa` and
  `alphav` (`{ type uniform; value ...; }` or a plain value) with
  `planeStress` and `thermalStress`; `0/T` is read always and written
  back. The controls are in `PIMPLE`: `compactNormalStress` (required),
  `accelerationFactor` (default 1).
- One `D` solve per outer corrector: the module's corrector loop lacks
  its `do`, so `nCorrectors` and the `D` tolerance change nothing.
- In steady cases (`d2dt2Schemes` default `steadyState`, else ddtSchemes')
  `D += (accelerationFactor - 1)(D - D.oldTime())` after each solve,
  from a run's second step (D.oldTime() is first made by that expression).
- Thermal stress solves the solid energy equation first (solver controls
  `e`); unsteady cases use the `DFinal` and `eFinal` controls.

Checked against OpenFOAM 13: plateHole and beamEndLoad with tight solvers
to 1e-13 (the tutorials' GAMG differs from OpenFOAM 13's in its first
iterations, 1e-4 after 100 plateHole iterations; beamEndLoad's 10000
match at write precision); gate foundationSolidDisplacement (a steady
thermal-stress case with acceleration and a d2dt2 Euler case) 1e-13.

### movingMesh (OpenFOAM 13)

A Foundation `movingMesh` case (the movingMesh/SnakeRiverCanyon tutorial)
moves its mesh as `vela moveDynamicMesh`, with OpenFOAM 13's rules where
they differ from v1912 (all Foundation cases with motion solvers):

- `inverseDistance` diffusivity: the face-cell wave's cell distances
  without the near-wall correction, and every boundary face takes its
  cell's distance (zeroGradient), not the wall distance; v1912's 0 on the
  listed patches made the tutorial's `quadratic inverseDistance` solve
  ill-conditioned.
- `cellMotion` boundary values: face::average weights the face's
  triangles by their areas projected on the face's mean normal (v1912
  uses their magnitudes), which differs on warped faces.
- Surfaces in `constant/geometry` and the `triSurface` geometry type.

Checked against OpenFOAM 13: SnakeRiverCanyon with tight solvers, 3 steps,
1e-11 (with the tutorial's GAMG at 1e-8 the two codes' solver paths
differ by 2 cm out of 50 m); gate foundationMovingMesh (SBRStress and
Laplacian solvers on a box pressed onto a wavy terrain) 1e-15.

### Potential free surface (isothermalFluid, OpenFOAM 13)

The potentialFreeSurfaceOscillatingBox and
potentialFreeSurfaceMovingOscillatingBox tutorials (`solver
isothermalFluid;`, a `waveSurfacePressure` p_rgh and a
`pressureInletOutletParSlipVelocity` U on the free surface) run as
`buoyantPimpleFoam` with OpenFOAM 13's rules:

- isothermalFluid solves no energy equation (the thermo is only
  corrected).
- `waveSurfacePressure`: p_rgh = -rho g.zeta with the patch density, and
  zeta stores its old time only once in the first time step (v1912 stores
  it twice). zeta is written with the fields.
- foamRun's time step: the step grows by at most `deltaTFactor` (1.2) per
  step, limited by `maxCo` and `maxDeltaT` (v1912 limits the growth to
  1 + 0.1 maxCo/Co).
- `sine` and `square` Function1 read `amplitude` (a Function1),
  `frequency`, `start` and `level` (required).
- A surfaceFieldValue `faceZone` given as a dictionary (`type box; zone {
  type patch; patch <name>; }`) is built by the zone generators, as
  createZones.
- On a moving mesh: divrhoU before the move, then the move, gh, the flux of
  rhoUf with correctUphiBCs, pcorr (fixed where p_rgh fixes its value),
  the relative flux, and rhoUf corrected after each pressure corrector.
- The free surface velocity's snGrad comes from its coefficients (as every
  mixed condition of every version), also between their update and the
  next evaluation: when the flux at a face turns inward, the stress
  gradient of the momentum equation sees the new inflow coefficients with
  the old face value.

Checked against OpenFOAM 13 with tight solvers: both tutorials (static 2 s,
moving 3 s) 1e-12; gate foundationPotentialFreeSurface (the same geometry,
shortened, built by blockMesh) to round-off.

### Rigid bodies in incompressibleVoF (OpenFOAM 13)

A floating body (`rigidBodyMotion` motion solver in
`constant/dynamicMeshDict`) in an `incompressibleVoF` case moves its mesh
points as OpenFOAM 13 does: with one body, a point at weight w moves by the
septernion interpolation of the body's transformation, translation scaled
by w and rotation `pow(q, w)` (the quaternion's angle from `acos`, whose
round-off at small angles OpenFOAM 13's points carry); weights within
machine epsilon of 0 or 1 stay fixed or move rigidly. The
`rigidBodyForces` function object (`body <name>;`) writes OpenFOAM 13's
format, and so does `forces` in Foundation cases:
`postProcessing/<name>/<startTime>/<type>.dat` with the
`# Time ... forces(pressure viscous) moments(pressure viscous)` header
(`rigidBodyForces` rows also give the body origin, its centre of
rotation), computed when written.

Checked against OpenFOAM 13 with tight solvers: gate
foundationRigidBodyVoF (a 2-D floating box with Pz and Ry joints, 10 steps
with three moving outer correctors) to round-off.

### XiFluid (OpenFOAM 14)

OpenFOAM 14's XiFluid holds two gas thermos, the unburnt gas
(`physicalProperties.u`, `T.u`, `h.u`) and the burnt gas
(`physicalProperties.b`, `T.b`, `h.b`), and their mixture by the regress
variable b (c = 1 - b): rho = 1/(b/rho_u + c/rho_b), psi alike, mu = b mu_u
+ c mu_b. The momentum and pressure equations are isothermalFluid's with the
mixture; the pressure corrector's `correctRho(p - p0)` adds psi dp to each
gas's density. Each step's thermophysical predictor:

- at ignition (bXiIgnited: the first step) the burnt gas takes h.b = h.u +
  hf_u - hf_b;
- b: an implicit predictor, upwind on alphaPhi.u = phi + phiSt (phiSt =
  interpolate(rho_u Su Xi) nf), with the stabilising sink rho_u Su Xi mgbStab
  max(bMin - b, 0), then OpenFOAM 14's MULES corrector with a density, the
  `div(phi,b)` scheme's flux corrections of phi and phiSt limited together;
- alphaPhi.u becomes the corrected b flux and alphaPhi.b = phi - alphaPhi.u;
- h.u and h.b: ddt(b rho h) + div(alphaPhi, h) + the stabilisation where b
  (or c) is below bMin + the kinetic energy and pressure work terms, with the
  b equation's source moving enthalpy (h.u + hf_u - hf_b) from one gas to
  the other;
- the thermo correction (both gases, then the mixture).

With RAS the flame diffusivity is rho nut (b's laplacian), the
stabilisation uses rho (nut + nu_gas), and each gas's heat flux is its
unityLewisEddyDiffusivity (the default; `Prt` from
`constant/thermophysicalTransport.u` or `.b`, default 1): alphat.u =
rho_u nut/Prt, computed at the start of each step, with alphaEff = kappa/Cp
+ alphat. The `equilibrium` Xi model sets Xi = 1 + profile (XiEq - 1) after
the b solve, with a `constant` XiEq and the `uniform`, `linear` (1 + 2 s
(0.5 - b)) or `cubic` (1 + s (2 (0.5 - b))^3) profile, s = `XiShapeCoeff`
(default 1).

The `transport` Xi model solves ddt(rho, Xi) + div(phi + phiSt, Xi) -
Sp(div(phiSt), Xi) - laplacian(Db, Xi) = rho R - Sp(rho (R - G), Xi), with R
= GEta XiEqEta/(XiEqEta - 0.999), XiEq* = R/(R - GEta), XiEq = 1 + profile
(XiEq* - 1) and G = R (XiEq - 1)/XiEq, the strain-rate reduction rho max((n
& n) tr(grad U) - n & grad U & n, 0) (default on), then Xi >= 1 and Xi <= 2
XiEqEta. It reads `0/Xi` and writes Xi. The `Gulder` XiEq is 1 + XiEqCoeff
(0.62) sqrt(u'/max(Su, SuMin)) Re_eta, with u' = sqrt(2/3 k) and the
Kolmogorov time sqrt(|mu_u/(rho_u epsilon)|) (`SuMin` defaults to 1% of the
initial mean Su); the `KTS` generation rate is GEtaCoeff (0.28) over that
time. The `Gulder` unstrained flame speed is W Phi^eta exp(-xi (Phi -
1.075)^2) (T_u/300)^alpha (p/1.013e5)^beta, on cells and patches, its
coefficients from the `fuel` sub-dictionary and Phi from
`physicalProperties.u`; the `RaviPetersen` speed is v1912's correlation
(its equivalence-ratio points named `PhiPoints`), also on cells and patches. `constantbXiIgnition` adds the sink rho_u
strength/(duration (b + 0.001)) on its cell zone while igniting, and
`bXiKernelCorr` the kernel-propagation sink rho_u Su Xi max(Ak f(b)/Vkd -
mgb/max(b, bMin), 0) with a `cylindrical`, `spherical` or `planar` kernel
area, both as OpenFOAM 14. The heat of formation that moves with the b
source is each gas's ha - hs at standard conditions (janaf keeps it in its
polynomial).

Stratified gases: `uInhomogeneous` (species `fu`, the field `fu.u`; the
mixture is the oxidant below fu = 1e-4, else fu fuel + (1 - fu) oxidant) and
`bInhomogeneous` (species `ft`, `ft.b`; fuel, oxidant and products of the
fully burnt mixture of ft, OpenFOAM's `stoichiometricAirFuelMassRatio`).
Each gas's species is solved before its energy, as ddt(b rho fu) +
div(alphaPhi.u, fu) + the bMin stabilisation - laplacian(alpha.u (kappa/Cp
+ alphat), fu) = Sp(bSource, fu), and the burnt gas's ft.b with the source
-bSource fu.u (the prompt mass fraction); at ignition ft.b = fu.u. The heat
of formation and the flame speed's equivalence ratio Phi = stoic fu/max(1 -
fu, small) are those of each cell's and face's mixture. A
`constant/reactionProperties.u` or `.b` with a reaction model other than
`none` is refused.

Supported so far: laminar flow and RAS models (turbulence on or off),
uHomogeneous/bHomogeneous and uInhomogeneous/bInhomogeneous gases, the `unstrained` laminar flame speed with
the `constant`, `Gulder` and `RaviPetersen` models, `uniformConstant`, `equilibrium` and
`transport` Xi (constant or Gulder XiEq, KTS generation), `bXiIgnited`,
`constantbXiIgnition` and `bXiKernelCorr` ignition, Euler time stepping,
serial runs. Periodic ignition (`period`, `combustionDuration`), the
curvature and differential-propagation Xi reductions and other models are
refused. The 1Dlaminar, 1D and moriyoshiHomogeneous (propane and hydrogen)
tutorials match OpenFOAM 14: their first step to round-off; later steps of 1Dlaminar within OpenFOAM
14's own spread when its initial pressure is perturbed by 1e-15, 1D to 1e-9
over 20 steps with linear schemes (its limitedLinear schemes on
near-uniform temperatures amplify round-off, in OpenFOAM 14 too), and
moriyoshiHomogeneous to 2e-7 over 20 steps with OpenFOAM's sequential DILU
order (`VELA_NATURAL_DIC=1`), below OpenFOAM 14's own spread after one step
(1.7e-6 with the pressure perturbed by 1e-12; the hydrogen case 1e-6, equal
to OpenFOAM 14's own spread over the same 20 steps). The stratified tutorial
matches to 1e-12 over 10 steps with linear convection of h, fu and ft and
tight tolerances; with its limitedLinear schemes the first step is 3e-4 off
in T.u, twice OpenFOAM 14's own spread with the pressure perturbed by 1e-12
(the limiter on the near-uniform h.u of the first outer iteration amplifies
round-off), and fu.u is 1.7e-6 off after 10 steps (OpenFOAM's own spread
6e-7). Gate `of14XiFluid` (a
laminar flame, a RAS flame with turbulence off, and a turbulent kernel in a
closed 2-D box with LaunderSharmaKE, transported Gulder/KTS Xi, the Gulder
or RaviPetersen flame speed, janaf gases, timed ignition and the kernel
correction, and the kernel with stratified uInhomogeneous/bInhomogeneous
gases).

### XiFluid (OpenFOAM 13)

A Foundation `XiFluid` case runs OpenFOAM 13's rewritten b-Xi model, not
v1912's XiFoam, and matches OpenFOAM 13 to 1e-10 on its 1D, stratified and
moriyoshiHomogeneous (propane and hydrogen) tutorials with upwind `ha` and
`hau` (with the tutorials' limitedLinear the shared multivariate limiter
switches on round-off and the runs agree to ~1e-6):

- `combustionProperties` with `laminarFlameSpeed { model unstrained |
  linearEquilibrium | transport | uniformConstant; }` (unstrained speed
  `constant`, `Gulder` or `RaviPetersen`) and `flameWrinkling { model
  uniformConstant | equilibrium | transport; }` with the `constant` or
  `Gulder` equilibrium, `uniform`, `linear` or `cubic` profile and `KTS` or
  `instability` generation rate. The uniformConstant Xi model (its b
  diffusivity is rho nuEff) and the instability equilibrium are refused.
- Ignition fvModels `bXiIgnited` and `constantbXiIgnition` (cell zone,
  `start`, `duration`, `strength`) with the `cylindrical` or `spherical`
  `XiCorr` kernel correction; the cell zones come from
  `constant/zonesGenerator`. `planar` is refused: OpenFOAM 13 itself
  cannot read its area. `multiCycleConstantbXiIgnition` (`period`,
  `combustionDuration`) ignites every period and, once a cycle's
  combustion has lasted `combustionDuration`, resets the solver as
  OpenFOAM 13 does at the first step past it: the burnt gas becomes exhaust
  gas (`egr += (ft - fu)(1 + stoichiometricAirFuelMassRatio)`, `ft = fu`),
  `b` and `Xi` go back to 1 (current and old time levels) and a transport
  `Su` to the unstrained speed. It needs the `inhomogeneousEGRMixture`
  (OpenFOAM 13 cannot reset the others) and Euler ddt. Engine cases that
  use it (engine2Valve2D) run with the `multiValveEngine` mesh mover and
  the meshToMesh topology changer (see the mesh swaps below).
- `inhomogeneousMixture` transports the fuel fraction `fu` (OpenFOAM 13's
  thermo mixes from `ft` and `fu`; v1912 derives fu from `b`).
  `inhomogeneousEGRMixture` adds the exhaust gas fraction `egr`
  (transported with the b diffusivity; in the mixture, the residual fuel
  and the Gulder flame speed, whose equivalence ratio is
  `stoic ft/(1 - ft - egr)` and residual fraction `egr`); RaviPetersen
  with egr is refused, as OpenFOAM 13 does.
- Before ignition (and between cycles) the unburnt enthalpy is set to the
  enthalpy before the thermo is corrected, so Tu equals T on that step (as
  OpenFOAM 13; v1912's XiFoam corrects the thermo first).
- `hConst` or `janaf` thermo; hConst and eConst energies use `Tref` =
  298.15 K by default in every Foundation case.
- `turbulence off` in a RAS model keeps the model with its initial
  viscosity (OpenFOAM's behaviour) instead of switching to laminar, in
  every case (Foundation and v1912 alike).
- alphat is predicted on the first PIMPLE outer iteration only
  (`transportPredictionFirst`, default on).

### Waves (OpenFOAM 13)

`constant/waveProperties` (Airy, Stokes2, Stokes5, solitary, as setWaves)
drives OpenFOAM 13's `waveAlpha` and `waveVelocity` conditions (the
level-set face fractions and averages of the gas and liquid velocities,
`liquid` switch, fixedValueInletOutlet coefficients) and the
`isotropicDamping` and `verticalDamping` fvModels (`lambda`,
`lambdaBoundary`, `scale` Function1s of the distance from each `origin`
along `direction`). OpenFOAM 13's `pressureInletOutletVelocity`
`tangentialVelocity` is a Function1 of time; with it `totalPressure` and
`prghTotalPressure` add `0.5 |tangentialVelocity|^2` on inflow faces, as
OpenFOAM 13. `CrankNicolson ocCoeff <Function1>` (a ramped off-centring
coefficient) is evaluated at the current time. The wave and waveSubSurface
tutorials match OpenFOAM 13 to 1e-12 (gate of13Waves). The `waveForcing`
fvModel (incompressibleVoF) forces the liquid fraction and velocity toward
the waves' level-set cell fraction and velocity, with the phase-fraction
sources in the MULES step and `scale (ddt(rho) + div(rhoPhi))` in the
momentum equation; the forcedUpstreamWave tutorial matches OpenFOAM 13 to
1e-12. `lambdaCoeff` (a forcing rate from the wave speed) and waveForcing
on moving meshes follow OpenFOAM 13 too (gate of13FloatingBody).
`writeForceFields` (waveForcing, isotropicDamping and verticalDamping)
writes `<type>:scale` and `<type>:forceCoeff` once, in the start time
directory, as OpenFOAM 13 does.

The `interfaceHeight` function object follows OpenFOAM 13 (serial runs):
at each location, a lineCellFace set along gravity through the whole mesh
(from `location + gHat |bounds|` to `location - gHat |bounds|`), and the
trapezoidal integral of alpha along it (`interpolationScheme` cellPoint,
the default, or cell) gives the interface height above the boundary and
above the location (`liquid false` integrates `1 - alpha`).
`postProcessing/<name>/<start time>/height.dat` and `position.dat` are
written at the start and at every write, in OpenFOAM 13's layout (gate
foundationInterfaceHeight; the wave tutorial's files are identical to
OpenFOAM 13's at the first writes).

### incompressibleVoF tutorials (OpenFOAM 13)

Foundation `incompressibleVoF` cases on moving meshes and with MRF follow
OpenFOAM 13 (checked to 1e-9 against OpenFOAM 13 on a sloshing tank, a
static tank with sub-cycled alpha and an MRF annulus):

- `dynamicMeshDict` in OpenFOAM 13's layout: `mover { type motionSolver;
  motionSolver <solver>; ... }` (v1912's dynamicMotionSolverFvMesh, e.g.
  the tanks' `solidBody` SDA motion) and `topoChanger { type refiner; }`
  with OpenFOAM 13's rules (below), alone, with a `solidBody` mover that
  moves the whole mesh (`cellZone all`; sloshingTank3D3DoF matches OpenFOAM
  13 to 2e-10 over 10 steps of refinement and unrefinement) or with a
  `rigidBodyMotion` mover of one moving body (floatingObject matches
  OpenFOAM 13 to 2e-9 over 5 steps that all refine). The Foundation solid-body
  function `sixDoFMotion` (CofG, `translation` and `rotation` Function1s,
  rotation in degrees, x then y then z) moves the mesh like v1912's
  `tabulated6DoFMotion` but with OpenFOAM 13's linear table interpolation;
  its tables can read one tuple file through `columns (0 1)`.
  `motionSolver motionSolverList; solvers { ... }` moves the mesh with
  each listed solver (solidBody, or one sixDoFRigidBodyMotion body) and
  adds up their displacements, as OpenFOAM 13 does, so a point that two
  zones share moves by both (gate foundationMotionSolverList, exact
  points, flow to 1e-13). Point fields take OpenFOAM 13's `internal`
  constraint patches (movingCone's mover alone matches OpenFOAM 13).
  A `solidBody` mover of one `cellZone` works with the refiner too, also
  across moving non-conformal couples (rotatingCube, below). Other movers
  with the refiner (solver lists, several moving bodies, a `cellSet`) and
  other topology changers are refused.
- The `refiner` topology changer follows OpenFOAM 13, which differs from
  v1912's dynamicRefineFvMesh: no refinement on the first step of a run,
  then every `refineInterval` steps counted before the time step advances;
  candidates are the cells whose own value lies between
  `lowerRefineLevel` and `upperRefineLevel` (no averaging to points),
  grown by `nBufferLayers` before refining; over `maxCells` whole levels
  are dropped; a split point is unrefined only when none of its cells was
  a candidate (no `unrefineLevel`). After a change the face velocity Uf
  is re-interpolated from the mapped U on the faces the change touched
  (new faces, split faces and the faces hexRef8 takes the new internal
  faces from; on unrefinement the faces that used a removed point next to
  a removed split point), then phi = Sf.Uf, correctPhi and the interface
  correction. With a mover the mesh is refined at its moved points before
  the motion of the step, a new point's initial position is the inverse
  of the last motion's transformation of its position, and the pressure
  keeps its reference level (OpenFOAM 13 does not set it again after a
  change; the reference cell keeps its label). With a rigid body a new
  point's initial position comes from the body's transformation scaled by
  its weight (three passes of the point-edge distance over the new initial
  points, the distance wave stopped beyond `outerDistance`), kept points
  keep their weights, a point of weight zero (up to DBL_EPSILON) keeps the
  displacement it took from its hexRef8 master point (an edge's lower
  point, a face's first point, the first point of a cell's first face), and
  the body continues from its state; new faces start at the point
  OpenFOAM 13 starts them. OpenFOAM 13's quaternion slerp (through acos of
  w), its swept-volume face centre (projected areas) and DBL_EPSILON
  weight limits are followed: on small rotations they decide the round-off
  of the mesh flux. A 3-D dam break with refinement and unrefinement
  matches OpenFOAM 13 to 1e-11, also in a closed turning box, and a cube
  floating in the dam break to 6e-9 (U in a few cells next to split
  faces; the other fields 5e-11) after 40 steps and 25 mesh changes (gate
  `foundationRefiner`). The refiner's `cellZone` limits the candidates to
  its cells (the buffer layers and the unrefinement are not limited), and a
  cell is a candidate when its error is above zero. With a `solidBody`
  mover of a `cellZone`, a new point takes the inverse of the last motion
  only inside the (mapped) zone. With moving non-conformal couples the
  refiner works on the unstitched mesh, as OpenFOAM 13 disconnects the
  couples first: the new face and cell middles and the face velocities it
  interpolates use the unstitched geometry, and the couples' faces are
  stitched again afterwards (their face velocities interpolated from the
  mapped U). After an unrefinement, a merged face of a condition that does
  not set its value on update (symmetry planes, zeroGradient) keeps its
  mapped value, the mean of its parts, until the pressure solve, as
  OpenFOAM 13's: the laplacian's non-orthogonal correction sees it. The
  incompressibleVoF/rotatingCube tutorial (a cube turning inside a sphere of
  non-conformal couples, the stationary part refined on alpha.water)
  matches OpenFOAM 13 to 7e-12 over 40 steps with 14 unrefinements on the
  tutorial mesh with tight pressure tolerances (gate
  `foundationRotatingCube`, on a coarse copy of the mesh). The refiner also
  works in the `compressibleVoF` and `fluid` modules (a buoyant `fluid`
  heated room matches OpenFOAM 13 to 3e-11 over 12 mesh changes, gate
  `foundationFluidRefiner`): every field is mapped, p_rgh and the buoyancy
  force too, rhoUf is re-interpolated from the mapped rho*U, then the
  compressible correctPhi. multiphaseEuler takes the refiner too, with
  the phases its moving meshes cover (isothermal or thermal, laminar or
  with phase turbulence models, no mesh mover at the same time, correctPhi
  yes): each phase's Uf.<phase> is
  re-interpolated from the mapped U.<phase>, the phases' divU is mapped,
  phaseSystem::correctPhi corrects to the mapped divU0, and the ddtCorr's
  old flux is Sf . Uf0 on every step of a refining mesh (a bubble column
  matches OpenFOAM 13 to 1e-10, gate `of13EulerRefiner`; with kEpsilon
  in the water it matches to 1e-12 over 40 steps). On a moving mesh each
  phase's wall distance and its wall functions' near-wall distances
  follow every move (water with kOmegaSST in the mixerVessel2D mesh
  matches OpenFOAM 13 to 2e-13, gate `of13EulerMovingMesh`). Thermal
  phases on a moving mesh take the old volumes in the energy equation's
  old parts and the absolute phase flux in the pressure work (air at 350 K
  in water with RanzMarshall heat transfer matches OpenFOAM 13 to 1e-12,
  same gate; with the refiner a thermal bubble column matches to 1e-12
  over 40 steps). In
  every module, OpenFOAM 13's correctPhi leaves the PIMPLE iteration
  non-final, so the predictors right after a mesh motion or change take
  the non-Final solver settings (it matters with one outer corrector and
  separate `U`/`UFinal` settings). Decomposed runs
  with a mover and the refiner work on the whole mesh at its moved points
  (each processor takes its part of the mover's initial points and
  weights); OpenFOAM 13 evaluates the processor patches after a change.
  floatingObject on 2 and 4 processors matches OpenFOAM 13's serial run to
  1e-8 over 5 steps on the tutorial mesh (gate
  `foundationFloatingObjectParallel`: 20 steps on a coarse copy against a
  serial run, and the serial run against OpenFOAM 13 to 5e-8). With
  `moveMeshOuterCorrectors`, OpenFOAM 13 rebuilds the flux from `Uf` after
  a refinement in every outer corrector, not only the first. Its `noSlip`
  takes the mesh's normal velocity on a moving mesh
  (`U = n meshPhi/|Sf|`). Non-conformal couples across processors (rotatingCube
  decomposed) still run as the cyclicAMI approximation described above.
  A restart with a mover and the refiner replays the refinement at the
  written initial points (`<time>/points0`), matching points that the
  refiner added while the mesh moved with looser tolerances (every match is
  checked cell by cell and face by face); OpenFOAM 13's restart makes rho's
  old level lazily on its first step, also when a refinement rebuilds the
  solver first, so a restart is not the uninterrupted run (floatingObject
  from OpenFOAM 13's own state at 2 s matches its restart to 1e-11; gate
  `foundationRefiner` floating restart). On restarts OpenFOAM 13/14 mark
  the mesh as moving only at its first motion: moving walls keep the
  velocity read, and with one rigid body the points of zero weight keep
  the displacement read.
- `nAlphaSubCycles` as a Function1 of the interface Courant number (a
  `polynomial` list), `contactAngle` walls (OpenFOAM 13's name for
  `constantAlphaContactAngle`, `limit gradient`) and `MRFnoSlip` walls.
- OpenFOAM 13's discretisation: the viscous stress with rho*nuEff and
  dev2(T(grad(U))) interpolated separately, the interface corrected after
  every mesh motion (with or without `correctPhi`), `maxAlphaCo` read only
  with `adjustTimeStep`, and SMALL = DBL_EPSILON (2.2e-16) in the ddtCorr
  coupling coefficient (v1912: 1e-15), with no coupling on any
  non-coupled patch. `VELA_V1912_FORMS=1` keeps v1912's forms.
- fvModels `VoFCavitation` (the cavitatingBullet tutorial's form) with the
  `Kunz`, `Merkle` and `SchnerrSauer` models (constant `pSat`, `liquid`
  either phase) and OpenFOAM 13's divergent-flow terms: the phase-fraction
  sources and the flux divergence in the MULES alpha predictor, the
  sources of both phases in the p_rgh equation and fvm::Sp(ddt(rho) +
  div(rhoPhi)) in the momentum equation. Static meshes and Euler time
  steps only. Matches OpenFOAM 13 to round-off over 20 steps of a
  vaporising channel; with interface compression on a nearly uniform
  vapour fraction OpenFOAM 13 itself amplifies round-off to ~1e-8 per
  step. On the first time step of a run the old density is the density
  after the alpha predictor (OpenFOAM 13 makes rho's old level only when
  the momentum equation asks for it), which matters whenever the initial
  velocity is not zero.
- `simulationType twoPhaseTransport` (the climbingRod tutorial's form):
  each phase reads `constant/momentumTransport.<phase>` and is laminar
  `Stokes` or `Maxwell` (`nuM`, `lambda`, stress field `0/sigma.<phase>`);
  the momentum stress is the sum of the phases' alpha-weighted stresses
  times their densities (OpenFOAM 13's interpolated-viscosity forms), and a
  Maxwell stress is transported with the phase flux the alpha predictor
  leaves, after the pressure correctors. fvModels
  `phaseLimitStabilisation` (`rate rLambda.<phase>`) holds the stress near
  zero where the phase is absent. Static meshes, Euler time steps and
  Gauss linear stress divergences only. Matches OpenFOAM 13 to ~1e-10 over
  10 steps of a turning rod in a viscoelastic liquid (gate
  `foundationTwoPhaseTransport`); the climbingRod tutorial matches to
  ~2e-8 after 10 steps, well inside the ~2e-5 that OpenFOAM 13 itself moves
  when its p_rgh tolerance changes from 1e-15 to 1e-14.
- Not matched yet: a rotating tank differs from OpenFOAM 13 by ~1e-5 at
  the contact line (VelaCFD agrees with v1912 there), and on translating
  meshes OpenFOAM 13's reworked MULES limiter moves alpha by ~1e-8.

### Engine meshes: the multiValveEngine mover (OpenFOAM 13)

`mover { type multiValveEngine; piston {...} valves {...} }` moves a piston
(`crankConnectingRodMotion` or a Function1 of crank angle) and valves (lift
tables, `minLift`) along their axes, each scaling its displacement per point
from 1 at the object to 0 at the static patches and frozen zones (frozen
layer thicknesses, `maxMotionDistance`, `travelInterval`, `cosineScale`), in
serial runs of `fluid`, `XiFluid` and `incompressibleFluid`. With it:

- controlDict `userTime { type engine; omega|rpm ...; }` runs in crank-angle
  degrees (times, write intervals, Function1 arguments, written time
  steps);
- the `cylinderHeadPoints` zone generator (constant/zonesGenerator) makes
  the point zone `cylinderHead`: the points above, along the piston axis,
  the lowest point shared by a liner patch and a static patch;
- zone generators with `moveUpdate yes` are generated again after every
  motion, as OpenFOAM 13 does; the zones' users keep the zones they started
  with, so the run stops if a motion would change one (zones in frozen parts
  of the mesh, such as kivaTest's ignition sphere, stay the same);
- OpenFOAM 13's `setTimeStep` function object sets the step from its
  `deltaT` Function1 (in crank-angle degrees, arguments and values) at the
  start of every step but the first, and only when `adjustTimeStep` is off
  (v1912's acts only when it is on);
- OpenFOAM 13's `fluidMaxDeltaT` function object (engine2Valve2D) limits
  the adjustable step to min(maxDeltaT(t), maxCo(t)/Co deltaT), both
  Function1s of crank angle, with the solver's other limits;
- `leanInhomogeneousMixture` (XiFluid) is v1912's inhomogeneousMixture:
  species ft and b, the fuel fraction from b.

kivaTest matches OpenFOAM 13 to 2e-7 through its ignition (-180 to -12 CAD)
with upwind schemes; with the tutorial's limitedLinear the limiters switch
on round-off of its near-uniform fields. Gates
`foundationMultiValveEngine` (cases "fluid", "head" and "maxDeltaT") and
`foundationXiFluid` (case "lean").

### Mesh swaps: the meshToMesh topology changer (OpenFOAM 13)

`topoChanger { type meshToMesh; times (...); timeDelta ...; }` with a
`velocityLaplacian`, `velocityComponentLaplacian` or `multiValveEngine`
mover runs in `incompressibleFluid`, `fluid`, `XiFluid` and `shockFluid`
(serial, from time 0), as OpenFOAM 13's movingCone and engine2Valve2D
tutorials:

- The mesh is swapped for `constant/meshes/<time>/polyMesh` when the mesh
  time (the run time, or with `repeat` / `cycle` the time folded back and
  forth) rounds to a listed time; the time step lands on the next swap.
  With an engine `userTime` the listed times are crank angles.
- The volume fields are mapped by cell-volume intersection (the overlaps
  OpenFOAM 13's advancing front reaches; an uncovered cell takes the value of
  the nearest mapped one) and the patch fields as OpenFOAM 13's intersection
  patchToPatch maps them: the source patch projected onto the target along
  its point normals, each target face taking the area-weighted mean of the
  source faces it couples with (patches paired by name; constraint patches
  such as wedges re-evaluated).
  Surface and point fields are not mapped: Uf is interpolated from the
  mapped U, the point velocity starts at zero and the old time levels are
  dropped. The first write after a swap writes the whole mesh.
- `shockFluid` also maps the thermo's own fields (psi, mu, alpha, e) as
  they are, not recomputed from the mapped temperature (the wave speeds of
  the first step after the swap come from the mapped psi), and K, and
  swaps before the step with the time step set from the old mesh's fluxes.
- `fluid` and `XiFluid` map the thermo's fields the same way (e and, for
  XiFluid, heu too) and build rhoUf from the mapped rho*U, as OpenFOAM 13's
  `rhoU` does; on a mesh with non-conformal couples rhoUf on the stitched
  faces is interpolated from rho*U after every move, and the case's
  `constant/zonesGenerator` zones are regenerated on each new mesh.
- The time step follows OpenFOAM 13's foamRun: limited by `maxCo` and
  `maxDeltaT`, growing by at most `deltaTFactor` (1.2) a step.

movingCone matches OpenFOAM 13 through its swaps to round-off (1e-14 in U
after the forward and backward swaps of the gate case; VelaCFD 0.12 and
earlier mapped the patch fields by projected face overlap, which left out
the slivers the point normals couple round the cone's corners and was 2e-3
off after the second swap; `VELA_MESH_TO_MESH_PATCH_OVERLAP=1` brings that
back, with an approximated notice). The `fluid` cone matches to 1e-10 after its
first swap. XiFluid/engine2Valve2D matches OpenFOAM 13 to 1e-12 up to the
first swap that opens a valve (100 CAD, upwind schemes), then differs by about 1e-3 in the
cells of the valve gap. Gate `foundationMeshToMesh`.

### MRF and SRF tutorials (OpenFOAM 13)

Foundation MRF cases follow OpenFOAM 13 (checked to 1e-9 against OpenFOAM
13 on an MRF annulus and on the rotor2DSRF form; the tutorials rotor2DSRF
and mixerSRF match to 5e-11):

- Every boundary face of an MRF zone takes the relative flux; walls turn
  with the zone through their `MRFnoSlip` velocity (v1912 splits the faces
  into included and excluded patches instead). `cellZone all` selects every
  cell.
- `MRFFreestreamVelocity`: a `freestreamVelocity` whose free stream
  `freestreamValue0` turns with the zone the other way,
  cos(theta) U0 - sin(theta) (axis x U0) with theta = |Omega| t
  (`MRFZoneName`, or the only zone).
- OpenFOAM 13's `freestreamVelocity` blends by the mean of the face and
  cell velocities; its normal gradient (in every version) comes from the
  mixed coefficients, not from the stored face value.
- `MRFnoSlip` sets Omega x r on every face of its patch (zone named by
  `MRFZoneName`, or the only zone), also where the patch leaves the
  zone's cells.
- `entrainmentPressure`: a fixed value p0 + 0.5 negPart(Un) |Un| (times
  the face density for a pressure in Pa; the `psi` high-speed form is
  refused).
- The flux correction ddtCorr uses OpenFOAM 13's face velocity Uf (rhoUf
  in `fluid`), whose flux is the absolute flux, on every face (v1912
  zeroes it on the zone faces), and none on a run's first step; this
  applies to incompressibleFluid, incompressibleVoF and fluid (Euler
  ddt only there). incompressibleVoF/mixerVessel2DMRF matches to 4e-13.
- Not matched yet: OpenFOAM 13 evaluates the velocity conditions once at
  the start of an MRF run, which changes a free stream whose file value
  differs from its cells (not the tutorials' case); the kEpsilon
  mixerVessel2DMRF tutorials differ in epsilon at four wall cells
  (incompressibleFluid 7e-5, fluid 8e-4 after one step); simpleRushtonMRF
  runs (steady PIMPLE with several correctors is run as SIMPLE) and one
  velocity component differs at 240 cells next to the stirrer even with
  single correctors.

### Mapped patches (OpenFOAM Foundation)

Foundation `mapped`/`mappedWall` patches give `neighbourRegion` and
`neighbourPatch` (no sampleMode): each face takes the neighbour patch's
face nearest its centre. `transformType none` maps in place,
`translational` uses `separation`, and without a transformType the
translation between the two patches' area-weighted centroids is used (none
when they coincide), as OpenFOAM computes it; `rotational` is refused.
`mappedValue` is v1912's `mapped` condition (`setAverage` defaults to
whether an `average` is given); `samePatch yes` takes another field's
values on the same patch (e.g. `T.gas` from `T.liquid` on a wall).

### Non-conformal couples (OpenFOAM 13)

OpenFOAM 13's `createNonConformalCouples` writes zero-face
`nonConformalCyclic` and `nonConformalError` patches and keeps the faces on
their `originalPatch` patches. On a static mesh the couples are stitched as
OpenFOAM 13 does: the original faces are intersected
(projected along the point normals of the original patches), each overlap
becomes a coupled face with its own area and centre, and the original faces
keep the uncovered rest, with OpenFOAM 13's edge and error corrections (the
stitched geometry is bit-identical to OpenFOAM 13's). Face fields carry the
coupled faces' values on the `nonConformalCyclic` patches, in OpenFOAM 13's
order (a restart reads them back). `fanPressureJump` and the other jump
conditions with `patchType nonConformalCyclic` act on the coupled faces
(not `energyJump` or `porousBafflePressure`). Wall functions on original
patches that are walls follow OpenFOAM 13's wall-cell fractions: a wall
cell whose wall is partly covered by the couple has its epsilon (omega) and
G set in proportion to the uncovered wall area.

Couples with a transform (`rotational` with `rotationAngle`, or
`translational` with `separation`) are stitched with the neighbour patch
moved by the transform, as OpenFOAM 13 does, and the coupled faces carry
the rotation (as a rotational cyclic does). Where the original patches end
on a cyclic (a periodic sector), the point normals, edge corrections and
counts at those edges are summed across the cyclic, as OpenFOAM 13's
stitcher does, so the stitched geometry stays bit-identical. A rotational
couple without `rotationAngle` is refused.

On a moving mesh in `incompressibleFluid` (pimpleFoam) the couples are
stitched again after every move, as OpenFOAM 13's moving stitcher does:
the face fields (Uf, phi and their old time levels, the mesh flux) are
mapped across the new stitch (area-weighted onto the original faces, then
shared out to the new coupled faces), and each original patch's
`nonConformalError` patch gets two faces per original face that carry the
mesh-flux mismatch of the faceted interface. On those faces the velocity is
`movingWallSlipVelocity` when the original patch's velocity is a moving
wall (`movingWallVelocity`, `movingWallSlipVelocity`), and the face
velocity Uf of every coupled and error face is the interpolate of U after
the stitch. A `movingWallVelocity` original patch (the uncovered rest of
its faces) takes the motion of its unstitched face centres, with the
normal part of the stitched faces' mesh flux, as OpenFOAM 13's. mixerVessel2D matches OpenFOAM 13 to round-off (fixed and
adjustable time steps, laminar and kEpsilon, restarts from OpenFOAM 13 or
VelaCFD output), and so does a rotating sector with rotated couples and
rotational cyclics. The moving impeller tutorial (cellLimited gradients)
cannot be compared beyond round-off: OpenFOAM 13 against itself with the
rotation speed changed by 1e-12 differs by 4e-3 after one step, because the
mesh flux of the error faces is round-off and its sign sets their wall
velocity. PIMPLE `correctMeshPhi yes` corrects the mesh flux of the cells
at the couples after each stitch so that it matches their volume change,
as OpenFOAM 13 does: the owner side of each coupled face takes the
neighbour side's flux, the `MeshPhi` equation (a Laplace equation on the
cells next to the couples, with the solver set in fvSolution; serial runs
only) takes up the rest, and what that solve leaves is swept back onto the
coupled faces. A rotating ring with a rotor interface that is not
concentric with the stator's matches OpenFOAM 13 to round-off, and so
does the first step of the incompressibleFluid propeller tutorial (about
1e-11). Not yet supported there (refused): a ddt(U) scheme other
than Euler, `moveMeshOuterCorrectors`, MRF zones,
jump conditions on the couple, and turbulence models with a wall original
patch. The error patches must be the last patches of the mesh (as
`createNonConformalCouples` writes them). The other solvers' moving
meshes and processor
couples still run each pair of original patches as a `cyclicAMI` pair
(with the couple's transform), reported as approximated (mixerVessel2D
then runs within about 0.5 % of OpenFOAM 13 after one step).

Couples between two regions of a foamMultiRun case (an owner and a
neighbour in different regions: `nonConformalMappedWall` patches) are
stitched as OpenFOAM 13 stitches them: the regions' original patches are
intersected together, the owner flag of the patch decides which side
cuts, each region gets the coupled faces in the same order on both sides
(so coupledTemperature maps face to face) and the rest of each original
face stays on the original patch and its `nonConformalError` patch. The
coupled faces are wall faces (patch-normal delta). The multiRegion/CHT
misalignedDuct tutorial matches OpenFOAM 13 to round-off over 5 steps
(gate `foundationRegionNcc`).

When a region of the case moves, all regions move first and then every
region with such couples is stitched again with all the moved points, as
OpenFOAM 13 does. The coupled faces keep fixed storage (unused slots are
placeholders), and the boundary values and condition state of the
coupled faces are carried across each restitch: area-weighted over the
old faces on the same original face, and a face over a part that had no
coupled faces before takes OpenFOAM 13's per-condition value (zero for
`movingMappedWallVelocity` and `noSlip`, the cell value for the others,
a zero gradient for `fixedFluxPressure`). `movingMappedWallVelocity`
takes the neighbour wall's motion; wall functions and the near-wall
distance include the coupled faces, and the wall distance wave crosses
sliding `nonConformalCyclic` faces one side at a time as OpenFOAM 13
does. The multiRegion/CHT notchedRoller tutorial (rotating fluid zone,
rotating roller, static block) matches OpenFOAM 13 to about 1e-7 over 3
steps with its own schemes and to 1e-8 with upwind turbulence (gate
`foundationRegionNcc` case "moving"). Refused: these couples in
decomposed cases, with a transform, and outside the multi-region
solvers.

OpenFOAM 13 engine foamMultiRun cases (multiRegion/CHT/engine2Valve2D)
run up to their first mesh swap: the engine user time (`userTime { type
engine; rpm|omega; }`) names times and sets the time step in crank-angle
degrees for every region, solid regions move with any single mover
(`solidBody` with `sixDoFMotion` and so on) and write their moved points
per region, `mappedWall` patches with `method intersection` couple the
temperatures area-weighted over the overlapping faces (recomputed as the
regions move; without a method they map from the nearest face), and a
fluid region without `p_rgh` and `g` runs without buoyancy. Function1
gains `repeat`, `crankConnectingRodMotion`, `scale` with `xScale`, a
unit on `constant` values and `table` with `format csv`; arguments of
mesh-motion functions are read in the user time unit, and
`$<file>!<path>` takes an entry from another dictionary file (relative to
the one being read). The tutorial matches OpenFOAM 13 to about 1e-7 over
its first 10 CAD (gate `foundationEngineRegions`: 4e-11). The fluid
region's `meshToMesh` topology changer (the swap at 100 CAD) rebuilds the
multi-region solver on the new fluid mesh: cells and patches are mapped by
the overlaps of the poly meshes (not the stitched geometry of the
couples), new cells that overlap nothing take the cells of the nearest
covered ones by OpenFOAM's stabilisation wave, and the faces of couples
between regions keep the values of their original faces (conformed,
mapped, unconformed on the new stitch) without the conditions being
evaluated. The first steps after the swap match OpenFOAM 13 to about
1e-4; the exhaust blowdown that follows is round-off chaotic (OpenFOAM 13
against itself with a pressure tolerance of 1e-13 instead of 1e-14
differs by 11% in U at 101.5 CAD, VelaCFD by 5%). Refused:
`thermalInertia` on intersection walls, a swap in a case with more than
one fluid region.

`incompressibleFluid` with `adjustTimeStep` takes OpenFOAM 13 foamRun's
time step: maxCo (no default) and maxDeltaT (no default) limit it once the
Courant number is above small, the step grows by at most `deltaTFactor`
(1.2), and without a limit (the first step of a run from rest) the step is
left as given, not fitted to the write times.
Also read for these cases:

- `movingWallSlipVelocity`: slip on a moving wall, whose normal velocity is
  the mesh flux velocity (or the normal part of the file value on a static
  mesh).
- The `cylindrical` function object (`origin`, `axis`, `field`,
  `toCartesian`, `result`): writes `cylindrical(<field>)`, or with
  `toCartesian` the Cartesian field back.
- `#includeFunc <name>(<args>)` reads the configuration file `<name>` from
  the case's `system` directory, else from anywhere under
  `$FOAM_ETC/caseDicts/functions` (OpenFOAM 13's readConfigFile): one field
  argument sets `field`, any number set `fields` and `objects`, other
  `key=value` arguments set that keyword, `name=` names the entry
  (otherwise the call without blanks), unset `fields` become empty and any
  other unset `<placeholder>` is an error. Function object types Vela does
  not implement are then reported as ignored (an error under `-strict`).
  Without an OpenFOAM etc directory, `fieldAverage(<field>, ...)` and
  `scalarTransport(<field>)` use built-in copies of the templates and the
  others are skipped with a warning. Checked against OpenFOAM 13's
  `foamDictionary -expand` on all 93 tutorials with `#includeFunc`.
- OpenFOAM 13's `Qdot` (the combustion model's heat-release rate field),
  `specieFlux` / `specieAdvectiveFlux` / `specieDiffusiveFlux` (the surface
  field `<type>(<specie>)`, kg/m^2/s: `flux(phi, Yi, div(phi,<schemesField>))
  /magSf` and `-interpolate(DEff) snGrad(Yi)`), `bXiProgress` (volume
  average of 1 - b), `time` (cpu and clock time), `uniform`, `tr` (of a
  fieldAverage `<vector>Prime2Mean`), `multiply` and `layerAverage` (patch
  layers walked through opposite faces, serial runs, `raw` sets; axis x, y,
  z or distance; `symmetric`) function objects. A function object's result
  hides a model field OpenFOAM does not register (Smagorinsky's and WALE's
  `k`), as in OpenFOAM.
- OpenFOAM 13's `cutLayerAverage` (`#includeFunc graphCutLayerAverage`):
  volume averages of cell fields in `nPoints` slabs normal to `direction`,
  the slab bounds moved by `nOptimiseIter` passes (default 2) so that each
  slab holds about the same count of cells; a cell that spans slabs is cut
  by the slab planes and shared by volume. `raw` graphs, axis default,
  distance, x, y, z or xyz, serial and decomposed runs, `cellZone all`.
  Refused: `distance` fields, `interpolate yes`, other cell zones.
- OpenFOAM 13's `cutPlane` surface (`#includeFunc cutPlaneSurface`): the
  polygons where a plane (`planeType` `pointAndNormal`, `embeddedPoints` or
  `planeEquation`) cuts each cell, or each cell of the cell zone `zone`,
  written as OpenFOAM 13's legacy `.vtk` file. Values are the cell values,
  or, with `interpolate yes`, `cellPoint` values at the points (each point
  in the cell of the last polygon that uses it). Decomposed runs merge the
  processors' points as OpenFOAM 13 does. Other interpolation schemes are
  refused.
- In OpenFOAM 13 cases `system/functions` replaces the controlDict's
  `functions`, as OpenFOAM 13 does. `-func` takes any OpenFOAM 13 function
  configuration file. `graphCutLayerAverage`, `cutPlaneSurface`,
  `reconstruct`, `streamlinesLine`, `streamlinesPatch`, `patchAverage`,
  `patchIntegrate` and `patchFlowRate` also work where no OpenFOAM is
  installed; any other `#includeFunc` without a configuration file is
  reported as ignored (an error with `-strict`; OpenFOAM 13 stops).
- OpenFOAM 13's `reconstruct` (`#includeFunc reconstruct(phi)`): the cell
  vector of a face field from its face values (fvc::reconstruct), written
  as `reconstruct(<field>)` with `extrapolatedCalculated` boundaries; other
  function objects (`streamlines` U, `sets`) can use it.
- OpenFOAM 13's `streamlines` seeded from a `boundaryRandom` set
  (`#includeFunc streamlinesPatch`): points on the patches' face triangles
  drawn by OpenFOAM 13's global random generator (seed 261782), so the
  tracks are the same as OpenFOAM 13's (serial runs).
- OpenFOAM 13's `power` (incompressible single-phase solvers): the face
  powers `stressUSf`, `pUSf`, `tauUSf` of the face forces tauf =
  interpolate(nuEff) (nf & interpolate(dev2(T(grad(U)))) + snGrad(U)) |Sf|,
  pIf = interpolate(p) Sf and their difference, the divergences
  `divStressU`, `divPU`, `divTauU` (extrapolated to the boundary),
  `divStressDotU`, `divTauDotU` (div(force) & U), `gradPU` (-grad(p) & U)
  and the differences `stressDDotGradU`, `pDivU`, `tauDDotGradU`, written at
  the start and at write times and visible to the function objects after it
  (the face ones in `surfaceFieldValue` too), with their domain integrals
  times `factor` (default 1e9) in `postProcessing/<name>/<time>/power.dat`.
  Gate `foundationPower` (laminar cavity, round-off).
- `#includeFunc adjustTimeStepToChemistry` (or the function object of that
  type) limits the time step of a reacting case with `adjustTimeStep` to
  the chemistry's smallest time scale. Compressible Foundation cases with
  `adjustTimeStep` follow foamRun's rule: the least of `maxDeltaT`,
  `maxCo`/Co times the step (only when `maxCo` is set) and the function
  objects' limit, at most `deltaTFactor` (1.2) times the last step, and
  before the first step only lowered.

### Dictionary directives (OpenFOAM Foundation)

- `#calc "<expression>"` is evaluated without compiling code: numbers,
  vectors and tensors with `+ - * / &`, `$name`, `${name}`, `$<type>name`,
  and the functions OpenFOAM 13's tutorials use (sqrt, pow, sin, cos, atan,
  ceil, round, degToRad, radToDeg, scalar, label, vector, cmptProduct,
  cmptSqr, Rx/Ry/Rz, transform, ...). Integer arithmetic stays integer as in
  C++, and the result is written at the stream precision (controlDict's
  writePrecision), as OpenFOAM does. `#calcInclude` is skipped.
- `#includeConstraint limitPressure(...)`, `limitLowPressure(...)` and
  `limitTemperature(...)` expand with OpenFOAM 13's template defaults.
- Entries that an `#include` brings into a file's top level and that nothing
  reads (`#include "caseSettings"` variable sets) are not reported as unread,
  nor are the unread values of such a dictionary when others are read through
  `$variables` (v1912 annularThermalMixer: `$:meshMotionProperties.omega`).
- With both a SIMPLE and a PIMPLE dictionary in fvSolution, only the one of
  the run's algorithm is read (steadyState default ddt scheme: SIMPLE).
- `$<file>!<keyword>` takes a value from another file
  (`${${FOAM_CASE}/0/T!TWind}`), and `$FOAM_CASE` expands inside `${...}`.
  An unterminated `${` in an include path disappears as in OpenFOAM's
  recursive expansion (`#include "${${FOAM_CASE}/system/x"`).
- Function1 `sine` and `square` take OpenFOAM 13's form: `amplitude` and
  `level` are Function1s of the entry's type (vectors too), `frequency` a
  number and `start` the phase origin. `coded` Function1s (`name`, `code`
  as the body of `value(x)`) are compiled as coded conditions are
  (see coded.md).
- `pressureInletOutletVelocity tangentialVelocity` is a Function1 of time.
- Laminar `generalisedNewtonian` with `viscosityModel CrossPowerLaw` (nu0 is
  the physical viscosity); its nu is written as `CrossPowerLaw:nu`. PIMPLE
  `transportPredictionFirst` and `transportCorrectionFinal` are read;
  `transportPredictionFirst off` with outer correctors is refused.
- Reynolds-stress models (LRR) take OpenFOAM 13's forms: the stress as a
  face flux (couplingFactor defaults to 1, no `div(R)` scheme needed),
  epsilon bounded by `nutMaxCoeff` and the OpenFOAM 13 epsilon wall function.
  ductSecondaryFlow runs (an R difference at the corners of walls and
  symmetry planes after the first step, 1e-6 after 20 steps).
- multicomponentFluid with `hePsiThermo` takes the fluid module's pressure
  corrector (as with `heRhoThermo`), not v1912 reactingFoam's.
  `coefficientWilkeMulticomponentMixture` mixes the thermodynamics by mass
  fraction and the species' viscosities and conductivities by Wilke's
  equation (up to 64 species).
- adjustPhi counts the flux of cyclic patches as inflow and adjustable
  outflow, as OpenFOAM 13 does (it scales only uncoupled patches).

### multiphaseEuler (OpenFOAM 13)

A Foundation `multiphaseEuler` case runs as v1912's
reactingMultiphaseEulerFoam (`basicMultiphaseSystem`) on a translation of
its layout:

- `constant/momentumTransfer` (drag, virtualMass, lift, wallLubrication,
  turbulentDispersion) and `constant/heatTransfer`, one dictionary of
  interfaces per model: `a_dispersedIn_b` is `(a in b)`,
  `a_segregatedWith_b` and `a_b` are `(a and b)`; `type none` entries are
  no model. The aspect ratio given inside a drag or lift model (also the
  lift of a `wallDamped` one) becomes v1912's aspectRatio table.
- Named blending methods in phaseProperties (`blending segregated;` in a
  model table, or an inline one): `continuous { phase c; }` is v1912's
  `none` with that continuous phase; `segregated` keeps only the
  segregated models.
- `surfaceTension` and `interfaceCompression` as interface dictionaries,
  `diameterModel none` (a phase that is never dispersed), SchillerNaumann,
  WenYu and Gidaspow drag without `residualRe` (OpenFOAM 13 dropped it;
  v1912's max(Re, residualRe) acts only above Re = 1000), the alpha
  controls `nCorrectors`/`nSubCycles` (default 1), a `limitPressure`
  fvConstraint's `min` (else no lower limit), and scheme names without
  phase names (`div(alphaRhoPhi,U)` for `div(alphaRhoPhi.air,U.air)`,
  OpenFOAM 13's rule, with `rho.<phase>` in the stress term).
- The run is flagged approximated: OpenFOAM 13 couples the phase momenta
  implicitly (`dragCorrection`, `VmDdtCorrection`), so its results differ
  (mixerVessel2DMRF: p_rgh 40% apart after ten steps).
  `populationBalances`, `phaseTransfer` and other phase systems are
  refused.

### isothermalFilm

`solver isothermalFilm;` (OpenFOAM 13's film module) runs as its own Vela
solver on a one-cell-thick film mesh. Each film cell needs one face on a
`filmWall` patch; a `filmSurface` patch is optional. Read: `delta`, `U`, `T`
(liquid `physicalProperties`, constant `sigma`, `deltaWet`), `constant/g`,
`filmContactAngle` with the `gravitational` contact-angle model, `alphaOne`
patches, and `maxCo`/`maxDeltaT` time-step control. `alpha` and
`alphaRhoPhi` are written as OpenFOAM 13 writes them. Refused: turbulence
models other than laminar Stokes, fvModels, coupled patches, other
contact-angle models, and film transfer fvModels to and from fluid or VoF
regions. rivuletPanel runs; its `turbulentInlet`
inlet uses other random numbers than OpenFOAM 13.

`solver film;` adds the film energy equation (laminar `unityLewisFourier`,
the default). In `foamMultiRun` cases, `film` regions run beside `solid`
regions (multiRegion/film/rivuletPanel): the film's `mappedFilmWall` and the
solid's `mappedWall` couple through `coupledTemperature`, and each outer
corrector runs OpenFOAM 13's module stages over the regions in
`regionSolvers` order (film continuity, momentum, film and solid energy,
then the film's alpha corrector), with OpenFOAM 13's time-step control
(the regions' smallest maxDeltaT, growth at most 1.2). The film side of the
coupling uses the conductivity of the film's last thermo update, as OpenFOAM
13.

A film region can also face a `fluid` region (multiRegion/film/rivuletBox):
the film's `mappedFilmSurface` and the fluid's `mappedExtrudedWall` couple
through `filmSurfaceVelocity` (film U: the fluid's tangential velocity with
`Cs` drag, or the fluid's laminar viscous stress when `Cs` is 0),
`mappedValue` (fluid U: the film surface velocity), `mappedFilmPressure`
(film p: the fluid's pressure, written into the film cells after the other
film patches are evaluated, as OpenFOAM 13) and `coupledTemperature`. The
fluid region runs OpenFOAM 13's buoyant transient `fluid` forms
(`interpolate(rho)*flux(HbyA)`, the stored and relaxed net force, the
pressure and density update at the end of each corrector, no pressure
reference for a compressible gas, alphat predicted at the start of the time
step, and dpdt starting at zero: p's old time is made by the first
`fvc::ddt(p)`) and the PIMPLE `hydrostaticInitialisation` start (`ph_rgh` from `0`,
`nHydrostaticCorrectors`, written back into `0`), which the
`prghTotalHydrostaticPressure` inlet/outlet uses. Validated against OpenFOAM
13 to 4e-11 (gate `foundationFilmBox`); the tutorial itself (with a fixed
film inlet instead of its random `turbulentInlet`) matches in the film and
panel to 1e-10 and in the air to its loose solver tolerances. Not ported
yet: film transfer fvModels to fluid or VoF regions (refused), and
`vela extrudeToRegionMesh` does not read OpenFOAM 13's film extrusion
dictionary yet (make the film mesh with OpenFOAM 13).

## v2412 overset cases

Overset cases written for v2412 (a controlDict banner of v2412 or later, or
the v2412 `holeLayers`/`useLayer` keys) run with v2412's overset rules:
the inverseDistance POROUS cells and hole handling, the coupled overset patch
(no convection through it, zero flux, the cell value as its face value), and
v2412's interpolation of every field-operation result at the acceptor cells
(one pass per operation, which matters for acceptors whose donors are
acceptors themselves). Validated against v2412, with tight solver
tolerances, on the tutorials of overPimpleDyMFoam, overSimpleFoam,
overRhoPimpleDyMFoam, overRhoSimpleFoam, overBuoyantPimpleDyMFoam,
overInterDyMFoam (simpleRotor, twoSimpleRotors, twoSquaresOutDomain,
floatingBody, floatingBodyWithSpring, rigidBodyHull),
overInterPhaseChangeDyMFoam (Schnerr-Sauer only), overCompressibleInterDyMFoam
(compressibleTwoSimpleRotors), overLaplacianDyMFoam and overPotentialFoam.

- `fvc::correctRhoUf` (overRhoPimpleDyMFoam, overBuoyantPimpleDyMFoam):
  v2412 interpolates the rho*U product at the acceptors before it forms the
  face values, so the moving-mesh rhoUf follows. Faces between an acceptor
  and a hole stay about 4e-8 from v2412's.
- overInterDyMFoam's written `p` (`p_rgh + rho*gh`): v2412 interpolates
  rho*gh and then the sum at the acceptors, and `gh` itself gets one pass
  each time it is rebuilt after a mesh update. The pass count only shows
  where meshes are each other's donors (rigidBodyHull's hull and propeller).
- `bound()` on overset meshes (v2412, k and epsilon): `max(psi, psiMin)` and
  its `fvc::average` are each interpolated at the acceptors before the
  bounded values are assigned, so a bounded acceptor takes the interpolated
  average of its donors' neighbourhoods.
- `staticOversetFvMesh`: the stencil is built once and fields are not
  interpolated by a mesh update.
- `fluxCorrection true` (or `massCorrection`) on a scalar overset patch, with
  an optional `zone`: after every matrix product the interpolated cells of
  the zone are shifted so the flux through the fringe balances, as v2412's
  overset patch does. PBiCGStab only, serial only; other solvers refuse it.
- `overCompressibleInterDyMFoam` (v2412 only): laminar or a single-mixture
  RAS model, no momentum predictor and no `moveMeshOuterCorrectors`; the
  per-phase transport, the Foundation forms and isoAdvector refuse. With
  surface tension the results stay about 2e-7 from v2412's: the interface
  curvature magnifies round-off in alpha in nearly uniform cells (without
  surface tension they agree to 1e-9).
- Restarts (transient v2412 overset solvers): the stencil is loaded at
  start-up without being updated, so the turbulence model's start-up
  evaluation interpolates nothing, and former acceptors start from the
  model's own nut (Cmu k^2/epsilon with kEpsilon), not the interpolated nut
  that was written. `overInterDyMFoam`, `overInterPhaseChangeDyMFoam` and
  `interPhaseChangeDyMFoam` (v2412) do no start-up flux correction, so moving
  walls keep the velocities read from the start time; the first step's body
  forces (sixDoF and rigid-body motion) see them. v1912 cases keep v1912's
  start-up rules.
- Open: when cells change type (a new acceptor, or a hole that opens), the
  first step after it can differ by about 1e-8 (simpleRotor, rotatingSquare).
- Gate: `tests/solvers/overset_v2412_validation.sh` compares against stored
  v2412 results.

## v2412-only applications

- **Multi-world runs** (`-world <name>` under `mpirun -app`, coupled by
  `mappedMixedField` with `sampleWorld`): see
  [parallel.md](parallel.md#multi-world-runs--world-openfoam-v2412).
- **compressibleInterIsoFoam** (compressibleInterFoam with isoAdvector
  advection, `reconstructionScheme` `isoAlpha` or `gradAlpha` or `plicRDF`):
  v2412's compressibility sources in the advection, the face velocity `Uf`
  in the ddt correction (written for restarts), the mixture viscosity and
  interface curvature kept from the previous temperature equation. Matches
  v2412 to about 1e-10 on the depthCharge2D/3D tutorials. interIsoFoam
  cases with a `reconstructionScheme` run in the v2412 dialect; see
  [multiphase.md](multiphase.md#openfoam-v2412-interisofoam-reconstructionscheme).

- **solidFoam** (energy transport in one solid region, the case root, with
  an `heSolidThermo`): `PIMPLE` solves the energy `nCorrectors` times per
  outer corrector with the time step on `maxDi` (no initial adjustment, as
  v2412); `SIMPLE` solves it `nNonOrthogonalCorrectors + 1` times per
  iteration, with an `Euler` ddt term if the schemes ask for one. The thermo
  is corrected after every solution, `betavSolid` is read when present, and
  `fvOptions` apply. On a moving mesh (`dynamicMeshDict` with one motion
  solver, such as the movingCone tutorial's velocityComponentLaplacian, or a
  solid-body motion) the mesh moves at the first outer corrector (every one
  with `moveMeshOuterCorrectors`), the time derivative takes the old level
  on the old volumes, and PIMPLE `meshFluxCorrection true` subtracts
  div(interpolate(rho h) meshPhi); the points, the motion fields and
  meshPhi are written. Refused there: motion lists, body motions,
  `betavSolid` and decomposed runs. `meshFluxCorrection` is ignored with a
  notice on a static mesh (v2412 stops there). The movingCone tutorial
  matches v2412 to 8e-13 over its 600 steps (gate
  `v2412SolidMovingCone`), and with its mesh held still to 1e-13 with
  PIMPLE, SIMPLE and a `betavSolid`. A steady run ends, as OpenFOAM's
  `simpleControl`, after the first iteration in which the first initial
  residual of every field named in `SIMPLE` `residualControl` is below its
  tolerance (that iteration is written).
- **Multi-material solids (OpenFOAM v2606 `pureZoneMixture`)** in solidFoam:
  `thermoType { type heSolidThermo; mixture pureZoneMixture; ... }` with one
  sub-dictionary of `mixture` per cellZone (and `none` for cells in no
  zone; a later zone wins where zones overlap), isotropic or `constAnIso`
  transport. The energy equation is v2606's: `fvm::laplacian(alpha, h) -
  fvc::laplacian(alpha, h) + fvc::laplacian(kappa, T)`, anisotropic solids
  with face tensors whose normal part is the harmonic mean of the two cells'
  `n & aniAlpha & n` (times Cp for kappa). Its boundary flux follows the
  walls' just-updated coefficients, as OpenFOAM's. Walls with
  `externalWallHeatFluxTemperature` take `kappaMethod
  directionalSolidThermo` (`alphaAni aniAlpha`, the conductivity along the
  wall normal) and `h`/`q` as constant PatchFunction1s. Static meshes
  without `betavSolid`; refused otherwise. Decomposed runs follow v2606's
  own decomposed run, which takes a processor face's properties from its
  own cell's zone (see docs/parallel.md). The v2606
  multiSolidWithAnisoConduction tutorial matches v2606 to 5e-15 with tight
  linear solves (its GAMG solves stop at slightly different points, so
  SIMPLE converges one iteration later), and gate `v2606MultiSolidAniso`
  (four materials with different Cp on skewed blocks) to 5e-15 and the
  same converged iteration. A case needs a v2412-or-later banner in
  `system/controlDict` (the tutorials have one) so `hConst` takes v2412's
  `Tref` default of Tstd.

- **acousticFoam** (the acoustic pressure wave equation
  `d2dt2(pa) - c0^2 laplacian(pa) = 0`, `c0` from
  `constant/transportProperties`): Euler `d2dt2`, the Laplacian explicit (so
  the matrix is diagonal and solved as OpenFOAM's `diagonal` solver; an
  equation relaxation factor is ignored with a notice, v2412 stops there),
  `PIMPLE` `nCorrectors` solutions per step, `solvePrimaryRegion`. The
  `acousticWaveTransmissive` condition (an `advective` outlet at the
  constant `advectiveSpeed`) is supported; the obliqueAirJet tutorial's
  `vibrationShell` (a finite-area Kirchhoff shell) is not. A restart from a
  time with `pa_0` is refused. Matches v2412 to 1e-15 on a pulse in a box.

- **kinematicParcelFoam** (pimpleFoam with a two-way coupled kinematic
  cloud, `constant/<cloud>Properties`, default `kinematicCloud`): the cloud
  evolves before the PIMPLE loop and its momentum source (explicit or
  semi-implicit) enters the momentum equation unscaled by `rhoInf`
  (`constant/transportProperties` gives `rhoInf`, the carrier density the
  cloud sees, with `mu = rhoInf nu`). The cloud is the basic kinematic one:
  no collision model and no packing models; parcels write `UCorrect` as
  v2412's. A Newtonian viscosity only; refused in parallel, on a moving
  mesh and with a surface film. Matches v2412 to 1e-13 (carrier and
  parcels), also after a restart. `PIMPLE` `solvePrimaryRegion no` evolves
  only the cloud (the carrier keeps its initial fields). v2412's
  `TomiyamaDrag` force (`sigma`, `contamination` pure, slight or full) and
  `FreezeParticles` cloud function (every parcel made inactive before each
  evolve's injection: it keeps its place while its velocity relaxes) are
  supported for kinematic clouds; the particleDrag tutorial's bubble
  matches v2412 bit for bit.

- **adjointOptimisationFoam, v2412 cases** (an `optimisation/designVariables`
  dictionary, `sensitivityType surfacePoints|surface|shapeESI|shapeFI|multiple`):
  the case runs in the v2412 dialect, which changes what is computed, not
  only the layout. The mesh-movement adjoint `ma` has v2412's source (the
  divergence of the flow term in every cell, reverse-linear face values),
  `surfacePoints` is v2412's E-SI form (face terms on every non-coupled
  wall and inlet/outlet patch, symmetry points reflected, divided by the
  point area), the adjoint eikonal term enters the flow term, and the wall
  distance follows v2412 (meshWave patch values from the cells, one
  combined wall patch, `SuSp` advection-diffusion form). With several
  primal or adjoint solvers the fields carry the solver names (`Up1`,
  `maas1`, `daas1`) and each adjoint solver's sensitivities are computed and
  written right after its solution. Objective files, `uniform/solvers` and
  `uniform/objectives` are written in v2412's layout. Nine of v2412's
  sensitivityMaps tutorials (all but motorBike) agree with v2412 to about
  1e-10 at tight solver tolerances.

- **adjointOptimisationFoam, v2412 shape optimisation** (`designVariables`
  of `type shape`, `optimisationManager steadyOptimisation`): volumetric
  B-spline boxes moved by steepestDescent, conjugateGradient, BFGS, DBFGS,
  SR1, SQP or constraintProjection with a fixed step (`maxInitChange` sets
  the first step). The update methods act on the boxes' active control
  point directions; v2412 skips BFGS's first-Hessian scaling when y.s is
  not positive and weights SQP's merit term by mu. Written as v2412 writes
  them: `uniform/updateMethodDict` (method state, counter, correction),
  `uniform/volumetricBSplines`, `uniform/volumetricBSplinesDesignVariables`,
  `<time>/polyMesh/points`, `optimisation/derivatives`,
  `morphingBoxConstraintDerivatives`, `CPUcost` and the weighted-objective
  file. v2412 `null` adjoint solvers (geometric objectives),
  `transformBox` control points and the objectives `uniformityCellZone`,
  `uniformityPatch`, `flowRate`, `flowRatePartition`, `nutSqr` and
  `powerDissipation` with `normalise` are read. A run restarts from its
  last time (continuation): the method's state, the control points, the
  moved mesh, the normalisation factors and the stored sensitivities are
  read back and the first cycle updates the design, as v2412. Bezier
  parameterisations compute v2412's E-SI, SI and FI derivatives. The 16
  v2412 shape-optimisation tutorials checked (sbend laminar and
  Spalart-Allmaras, fork-uneven, NACA0012 constraintProjection, the laminar
  Bezier sbend) agree with v2412 to round-off over three cycles at tight
  solver tolerances; Spalart-Allmaras runs drift apart from round-off
  after about three cycles, amplified by the wall-distance iteration.
  `updateMethod ISQP` updates volumetric B-spline shapes too, with v2412's
  line searches (`ArmijoConditions`, `stepUpdateType` bisection or
  quadratic, `minRatio`, `c1`, `maxIters`; written to
  `uniform/lineSearch`), double-sided constraints
  (`isDoubleSidedConstraint` with the objective's `target` and
  `targetLeft`), control-point bounds (`lowerBounds`/`upperBounds`,
  `lowerBound`/`upperBound`, `lowerCPBounds`/`upperCPBounds` or
  `nonOverlappingCPs`, moved with the design by `updateBounds`; written to
  `volumetricBSplinesDesignVariables` and
  `optimisation/controlPoints/<box>lowerBounds<time>.csv`) and the
  `optimisation/convergence` criteria (`designVariables`, `objective`,
  `feasibilityThreshold`). The SQP sbend with ISQP, an Armijo search, a
  double-sided volume constraint and `nonOverlappingCPs` agrees with v2412
  over four cycles; its step scale `eta` to 2e-7, as the interior point
  amplifies round-off. The solver-level `consistent` key, which v2412
  ignores, is ignored. Line searches with the other update methods run
  but are not yet checked against v2412. Refused: Bezier optimisation
  loops.

- **adjointOptimisationFoam, v2412 adjoint k-omega SST**
  (`adjointRASModel adjointkOmegaSST`, with the primal `kOmegaSST`): the
  adjoint `ka` and `wa` equations with their v2412 conditions
  (`adjointZeroInlet`, `adjointOutletKa`/`adjointOutletWa`,
  `adjointFarFieldTMVar1`/`adjointFarFieldTMVar2`, `kaqRWallFunction`,
  `waWallFunction`), the mean-flow source of the adjoint momentum
  equation, the wall-function terms (including dJ/dnut of `force` and
  `moment` objectives) and the FI sensitivity term. As in v2412, the
  model's terms are interpolated with `reverseLinear` unless
  `interpolationSchemes` names them (`coeffsDiff`, `div(dR_dGradOmega)`,
  `div(dR_dGradK)`, `sourceAdjontkOmegaSST`), and the primal model is
  validated again before every primal solution, after the adjoint model
  has reset omega in the wall cells. v2412's sbend and NACA0012 lift
  k-omega SST tutorials agree with v2412 to 2e-9 in the sensitivities
  after 30 iterations. Refused: several primal solvers, decomposed runs,
  averaged primal fields, `F3`, coupled patches, other interpolation
  schemes for these terms and objectives with cell sources for k.

- **adjointOptimisationFoam, v2412 topology optimisation**
  (`designVariables` of `type topO`, `updateMethod nullSpace`, a
  `topOSource` in `fvOptions`): porosity-based, laminar. The design is one
  value per cell, Helmholtz-filtered (`radius` or `meanRadiusMult`,
  `growFromWalls`) and projected with any of v2412's interpolation
  functions (linear, tanh, sinh, SIMP, exp, BorrvallPetersson, invBP);
  `betaMax` is given or Darcy-based (`DarcyCoeffs`, the inlet's width in
  2-D, its hydraulic diameter in 3-D). nullSpace honours
  `strictMaxDVChange` and reads its keys from `updateMethod` itself or
  its `nullSpace` sub-dictionary; fixed porous zones, `IOcells` and
  `adjointPorousZones` are applied; a start-time `alpha` field sets the
  initial design. Each primal and adjoint solver takes its SIMPLE
  controls (`consistent`, `momentumPredictor`,
  `nNonOrthogonalCorrectors`) from its own `solutionControls`, as v1912
  and v2412 do; objectives may carry a `target`; outlets may use
  `adjointOutletVelocityFlux`. Written as v2412 writes them:
  `uniform/topOVars`, `uniform/updateMethodDict`, `alpha`, `alphaTilda`,
  `beta`, and the fluid-solid interface after each design update in
  `optimisation/topOIsoSurfaces` (VTP and STL; serial runs). R_05x,
  R_10x, R_20x_massConstr, Dual_Bottleneck 30-70 and the 3DBox `losses`
  cases on a coarser mesh agree with v2412 to round-off over three
  cycles at tight solver tolerances. `updateMethod ISQP` (v2412's
  interior-point SQP over an L-BFGS Hessian, with `preconditioner`
  `diag`, `invHessian` or `ShermanMorrison`, `includeExtraVars` with the
  penalty `c` as a Function1 of time, `targetConstraintReduction`, and
  the `meritFunction` file) updates topology designs too; R_10x-init
  agrees exactly over three cycles, and the 3DBox SQP cases to the
  round-off of their adjoint solutions, which the interior-point
  iterations amplify about a millionfold in OpenFOAM as in VelaCFD.
  Turbulent (Spalart-Allmaras) porosity runs too: `topOSource` acts on
  `nuTilda`, on the v2412 `advectionDiffusion` wall distance `yWall`
  (recomputed, warm-started, after each design update) and on the adjoint
  `nuaTilda` and `da` equations, which add their own topology
  sensitivities (`includeDistance`, `adjointEikonalSolver`);
  `adjointOutletNuaTildaFlux` outlets are read. Several adjoint solvers may
  share the primal solver (one adjoint model and eikonal equation each);
  as in v2412 each solver's sensitivities follow its own solution, so the
  `da` written with a later solver's fields is already solved. The turbulent
  linear/losses, losses-massConstr and uniformity-losses tutorials agree with
  v2412 to 9e-13 over two cycles; the BP ones agree to 1e-12 after the first
  cycle (ISQP then amplifies round-off).
  Level-set designs (`designVariables` of `type levelSet`, `updateMethod
  MMA`) run laminar and with Spalart-Allmaras: the design starts as the
  wall distance, is Helmholtz-filtered, and its zero contour seeds a
  signed distance whose smoothed (`sigmoidal` or `smooth`) Heaviside sets
  `beta`; MMA is Svanberg's method with v2412's asymptote and move-limit
  rules and its `uniform/updateMethodDict` state. The tutorials' volume
  constraint uses the `stepRamp` Function1, which is now read everywhere.
  Laminar R_05x_NB_01x agrees with v2412 to 3e-13 and turbulent
  R_05x_NB_01 to 2e-11 over two cycles.
  The tutorials' `reEval` runs (a `singleRun` without an `optimisation`
  dictionary, its adjoint solver `active false` with
  `computeSensitivities false`) run in cases whose controlDict banner says
  v2412: the primal is solved and the objectives evaluated, the adjoint
  fields are created but never solved, and the solver dictionary carries
  an empty `sensitivities` list, as v2412 writes them. The R_10x reEval on
  a mesh made by v2412's cfMesh from the optimised shape agrees with v2412
  to 7e-14; VelaCFD does not yet run cfMesh itself.
  Refused: line searches for topology designs, MMA with
  `dynamicRhoInitialisation`, level-set designs in parallel runs, and
  restarts of a topology run.

- **vibrationShell** (an acousticFoam pressure patch carrying a v2412
  `KirchhoffShell` plate on its finite-area mesh, as the obliqueAirJet main
  tutorial): every coefficient update evolves the plate (once per pressure
  matrix, as v2412) and sets the gradient `rho*a` with `valueFraction` 0.
  The plate solves `d2dt2(w) + D/(rho h) laplacian(laplacian(w))` with the
  `f0`, `f1`, `f2` damping terms, `nSubCycles` sub-steps and
  `nNonOrthCorr + 1` solves (diagonal solver), following v2412's old-time
  bookkeeping (sub-cycles have their own time indices; the model saves and
  restores the old levels), with `clampedPlate` edges that also zero the
  faces beside them. The `externalFileSource` finite-area option
  (`constant/` or `system/faOptions`) adds a sampled pressure: an ensight
  surface series (ascii or C binary, one part, tria3/quad4/nsided, values
  read as floats), smoothed by `filterRadius`/`filterSweeps` (v2412's
  FilterField, area weights as v2412 indexes them), mapped by planar
  interpolation and interpolated in time, once per time index. Writes
  `ws_`, `as_` and `h_<region>` under `<time>/finite-area/`. Refused:
  boundaryData samples, `setAverage`, `offset`, other finite-area options,
  restarts from `ws_<region>_0`, decomposed runs. In a v2412 case the plate's
  Laplacian applies the non-orthogonal correction on every mesh (v2412 has
  no 0.1 degree cut-off), keeps the skew correction vectors however small,
  and takes the `lnGradCorr(<field>)` gradient from `gradSchemes`
  (`Gauss linear` or `leastSquares`).

- **velocityFilmShell** (a gas wall patch carrying a v2412
  `kinematicThinFilm` on its finite-area mesh, as the inclinedPlaneFilm and
  filmPanel0 tutorials): the film is evolved once per time step from the
  gas shear (`-snGrad(U)`), its velocity becomes the patch value and the
  condition then returns `refValue` 0 (`zeroWallVelocity true`, default) or
  the film velocity. The film solves `Uf` and `hf` with the v2412 PIMPLE
  layout (`nOuterCorr`, `nCorr`, `nFilmCorr`, `momentumPredictor`) from
  `system/finite-area/faSchemes|faSolution`, with liquid thermo at `pRef`
  and `T0`, gravity, surface tension, `Cf` gas friction, the
  ManningStrickler/quadraticProfile/linearProfile/DarcyWeisbach wall
  friction and the `dynamicContactAngle` force (`Utheta` or `Ttheta`, a
  normal distribution from OpenFOAM's `Random(0)` sequence; v2606 keeps
  the angle as the field `dynamicContactAngle:theta`, read if present and
  written with the film, so without `Utheta` and `Ttheta` each step adds a
  sample to the last angle). Written as
  v2412 does under `<time>/finite-area/`. `makeFaMesh` reads
  `system/finite-area/faMeshDefinition` and writes
  `constant/finite-area/faMesh`; finite-area `limited` lnGrad schemes and
  `#eval` with vectors (`vector()`, `&`, `^`, `mag`) are read. v2412's
  finite-area `inletOutlet` uses `valueFraction = neg(phi)` (v1912
  `1 - pos(phi)`); fixedValue and mixed finite-area patches keep their
  values when the film bounds `h`, as v2412. The `filmSeparation`
  injection model (`OwenRyley`, film curvature from the gradient of the
  face normals, `definedPatchRadii`, `minInvR1`, `deltaByR1Min`) and the
  `limitHeight` finite-area option (`system/faOptions`, `selectionMode
  all`) are read. With kinematicParcelFoam, a `kinematicSurfaceFilm` cloud
  model couples the parcels to the film (drippingChair,
  pitzDailyWithSprinklers): `absorb` adds the parcels' mass, momentum and
  impact pressure to the film sources, `bounce` reflects them, and
  separated film mass is injected as parcels `injectionOffset` x
  max(d, h) off the wall (`minDiameter` drops small ones). With
  reactingParcelFoam, a `thermoSurfaceFilm` cloud does the same on a
  velocityFilmShell film (no film region; liquidFilmStepWithSprinklers),
  its ejected parcels taking the film's temperature `T0` and liquid heat
  capacity; `const`/`hConst` thermo with a `reactingMixture` is read, and
  the `setTimeStepFaRegion` function object shortens the step to keep the
  film Courant number below `regionFaMaxCo`. `splashBai` splashes onto
  such films as v2412's (optional `dMinSplash`/`dMaxSplash`; the splash
  velocity sum starts at the second parcel). A finite-area mesh over several
  velocityFilmShell patches gets one film per patch, as in v2412: each patch
  takes its own film's surface velocity, while the cloud,
  `setTimeStepFaRegion` and the written film fields see the first patch's
  film (splashPanelFilm). v2412's
  `coneInjection` shuffles its injector order with the cloud's random
  numbers before each parcel; the v2412 cloud does the same. Refused:
  turbulent films, the `BrunDrippingInjection` and `curvatureSeparation`
  injection models, `splashBai` and `parcelTypes` on area films, the plain
  `contactAngle` force, film pressure input `p`, and cloud films
  (`kinematicSurfaceFilm`, `thermoSurfaceFilm`) in decomposed runs.
  Decomposed runs of the film alone work: each processor evolves its part
  of the area mesh across the processor edges, with its own `Random(0)`
  sequence as v2412 (gate `filmShell` case manningPar; filmPanel0 on 4
  processors gives v2606's film fields to 1e-13). The
  tutorials match v2412 to round-off (filmPanel0's inletOutlet side patch
  picks its branch from the sign of v2412's round-off noise in `h`, so
  `pf` differs there by up to 6e-4). Finite-area convection of a vector
  (`fam::div`) removes the normal component of the convected flux, as
  OpenFOAM (v1912 and v2412) does; this matters on curved or bent films
  and also changes liquidFilmFoam results on such meshes.
  values when the film bounds `h`, as v2412. Refused: turbulent films,
  injection models, the plain `contactAngle` force, film pressure input
  `p` and decomposed runs. The tutorials match v2412 to round-off
  (filmPanel0's inletOutlet side patch picks its branch from the sign of
  v2412's round-off noise in `h`, so `pf` differs there by up to 6e-4).
- **surfactantFoam, sphereSurfactantFoam and liquidFilmFoam on v2412
  cases**: the v2412 file layout (`system/finite-area/faSchemes|faSolution`,
  area and edge fields read from and written to `<time>/finite-area/`, the
  volume fields `Cvf`, `H` and `U` in `<time>`), chosen by the files
  present. With the v2412 banner the area mesh geometry follows v2412: the
  point area normals use the "face dual method" (each face adds, at each of
  its points, two half-edge triangle normals around its point average,
  weighted by the inverse squared side lengths) and the skew correction
  vectors are always kept (v1912 drops them below a skewness of 0.1). The
  planeTransport and sphereTransport tutorials match v2412 to round-off.
  The v2412 `surfaceCourantNumber` function object runs in these solvers:
  `0.5 deltaT sum|phis|/S` per face, its min, max and mean in
  `postProcessing/<name>/<startTime>/surfaceCourantNumber.dat` and the
  field (`result`, zeroGradient patches) at its write times; a `cache`
  sub-dictionary of `faSolution` is read (v2412 recalculates a cached area
  gradient whenever its field changed, so it changes nothing). The
  liquidFilmFoam cylinder tutorial matches v2412.
- **Immersed moving bodies on a film (OpenFOAM v2606
  `kinematicThinFilmIBM`)**: `liquidFilmModel kinematicThinFilmIBM` reads
  the bodies from `constant/regionFaIBMProperties`, one sub-dictionary per
  body with a closed `surface` (Wavefront OBJ, `<constant>/...`), a
  `solidBodyMotionFunction` and optional `solveType` (`direct`, the
  default, or `invDistance`) and `stencilRadiusFactor` (1.5). Each step
  the bodies move, film faces whose centres lie inside a body take its
  velocity, the faces next to them a blend of the body velocity at the
  nearest surface point and the film velocity interpolated from the film
  faces within the stencil radius of a point outside it, and the momentum
  equation gets v2606's forcing `(UEqn(Ustar) - rhs) & Ustar` on those
  faces. Writes `Ustar` under `<time>/finite-area/` and `faceType` (the
  last body's 0 film, 1 forcing, 2 inside) in the time directory, as
  v2606. v2606's `sine` and `cosine` Function1s are integrable (it takes
  the other wave form at the two ends, without the 1/(2 pi frequency)
  factor), which `rotatingMotion` uses; earlier releases refuse them there.
  The windshield tutorial matches v2606 to the 6 written digits over its
  first 500 steps, and gate `filmIbmV2606` (two bodies, sine and constant
  rotation, both stencil weightings, rain absorbed by the film) to 5e-11.
  `makeFaMesh` matches `polyMeshPatches` against patch groups too, as
  OpenFOAM does (the tutorial lists the group `wall`). Decomposed runs
  follow v2606: the stencil radius comes from the forcing faces of every
  processor, donors are searched on every processor and ordered as v2606's
  mapDistribute orders them (the forcing face's own processor first), and
  faces are typed from internal edges only, so a decomposed run differs
  from the serial one next to processor edges as v2606's does (windshield
  on 2 processors matches v2606's 2-processor run to 1e-11; gate
  `filmIbmV2606` has a 2-processor stage). Refused: surfaces with line
  elements and paths not under the case.

## Where newer releases compute something else

These differences between OpenFOAM v2412 and v1912 were found by running
v2412's tutorials through both and through VelaCFD; VelaCFD agrees with
v1912 on each:

- **k-epsilon**: v2412 writes the epsilon production as
  `C1 Cmu k GbyNu` instead of `C1 G epsilon/k` (equal only when nut is
  up to date), so k, epsilon and nut drift by 1–15% over a few steps
  (annularThermalMixer, PDRFoam flamePropagationWithObstacles).
- **Radiation**: the incident radiation `G` of fireFoam's smallPoolFire2D
  differs completely.
- **rhoCentralFoam**: forwardStep takes different time steps.
- **AMI weight cache (v2606)**: a `cyclicAMI` patch with `cacheSize`
  above 0 makes v2606 store the AMI weights per rotation angle and, once
  the rotor reaches an angle it has stored, blend two stored sets instead
  of computing the AMI. VelaCFD computes the AMI at every step, as v2606
  does with `cacheSize 0`, and says so in a notice. The cached steps of
  v2606 (2606 rc2) are not conservative across the interface: in
  `mixerVesselAMI2D` the owner side carries a net flux of about 2e-6 per
  step (1e-10 without the cache), and the first cached step moves U by
  5e-2 from the uncached run. Blending the same stored sets in VelaCFD
  gives the uncached answer (1e-5), so the v2606 difference is not in
  the blend itself.

Some tutorials differ by a few per cent between VelaCFD and both OpenFOAM
releases after a handful of steps at their own (loose) solver tolerances:
the linear solvers stop after a different number of iterations. With the
tolerances tightened (relTol 0, tolerance 1e-14) the results agree again;
for example rhoSimpleFoam angledDuctExplicitFixedCoeff goes from 7% to
3e-11, and simpleFoam backwardFacingStep2D (strongly stretched cells, GAMG
at relTol 0.1) from 38% to 1e-11. `tests/io/foundation_fluid_validation.sh` runs a lock exchange as
a Foundation multicomponentFluid case (multicomponentMixture,
multivariateIndependent, Foundation setFieldsDict) and as a v1912
rhoReactingBuoyantFoam case: the same bits on both layouts and 1e-12 from
OpenFOAM v1912; and v1912's hotRadiationRoom rewritten as a Foundation
`fluid` case (radiation names, wall emissivity in G): the same bits.

## Checks

`tests/solvers/solid_foam_validation.sh` runs solidFoam (transient and
steady, with a `betavSolid`) against a one-solid-region chtMultiRegionFoam
/ chtMultiRegionSimpleFoam case run by OpenFOAM v1912 (v1912 has no
solidFoam but solves the same solid equation); T agrees to 1e-13.
`tests/solvers/acoustic_foam_validation.sh` runs acousticFoam against an
independent implementation of v2412's algorithm (v1912 has no acoustic
solver); pa agrees to 1e-14.

`tests/io/newer_openfoam_validation.sh` runs a Foundation-dialect case, a
case with its mesh in `0/polyMesh` and a v2412-syntax case (table file,
wall-function blending, `direction backward` streamlines, a `sets`
dictionary, fvOptions `sources`, a Function1 relaxation factor) through
VelaCFD, and the same cases in v1912 form through OpenFOAM v1912; fields,
streamline tracks and sampled lines agree to 1e-12. It also runs the laminar
damBreak written as a Foundation incompressibleVoF case against v1912's
interFoam on the tutorial layout.
`tests/cht/foundation_multi_run_validation.sh` runs a heated plate under a
water channel as a Foundation foamMultiRun case and as a v1912
chtMultiRegionFoam case; VelaCFD on either layout and OpenFOAM v1912 agree
to 1e-11.

`tests/multiphase/foundation_compressible_vof_validation.sh` compares
compressibleVoF cases (perfect fluid, `bound`, liquid water, adjustable
time step, cavitating channels with total-pressure inlet and outlet, a
rocking tank) with results written by OpenFOAM 13 and stored in
`tests/multiphase/data/foundationCompressibleVoF` (`MAKE_REFERENCE=1`
with OpenFOAM 13 sourced writes them again).
