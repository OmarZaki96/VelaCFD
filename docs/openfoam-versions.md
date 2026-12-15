# Cases from newer OpenFOAM versions

VelaCFD reproduces OpenFOAM **v1912** (OpenCFD/ESI). It also reads case
files written for newer OpenFOAM releases: the ESI line up to **v2412**
and the OpenFOAM Foundation line (**v11–v13**, the `foamRun` solver
modules). This page lists what is translated, and where newer releases
compute something different from v1912 (VelaCFD keeps v1912's results
there).

## OpenFOAM v2412 (ESI) syntax

| Case file entry | Handling |
| --- | --- |
| `streamLine` / `wallBoundedStreamLine` `direction forward \| backward \| bidirectional` | read (v1912's `trackForward` still works; giving both is an error). Bidirectional seeds a backward and a forward particle per seed point, written as separate tracks, as v2412 does. |
| Mesh in a time directory (`PDRMesh -overwrite` writes `0/polyMesh`) | the mesh is read from the latest time directory, at or before the start time, that has `polyMesh/faces`, else from `constant/polyMesh` (OpenFOAM's faces instance rule). `cellSet` selections of fvOptions are read next to it. |
| Function1 `table` with `file "<constant>/name"` | the table list is read from that file. `$FOAM_CASE/`, `<case>/`, `<constant>/` and `<system>/` expand in table and CSV file names. |
| `timeActivatedFileUpdate` `timeVsFile` names with `<system>/`, `<constant>/` | expanded. |
| `div(phi,Yi_h) Gauss multivariateSelection { Y scheme; ...; h scheme; }` (fireFoam, reactingFoam) | one limited scheme per field. |
| Wall functions with `blending stepwise` | read; `stepwise` is v1912's behaviour. Other blendings are refused. |
| `sets { name { ... } }` (a dictionary instead of a list) in `sets` function objects | read. |
| `plane` surfaces without `planeType` (`point`/`normal` given directly or in `pointAndNormalDict`) | read as `pointAndNormal`. |
| fvOptions `semiImplicitSource` with `sources { field (Su Sp); }` or `{ explicit Su; implicit Sp; }` | read (v1912's `injectionRateSuSp` still works); explicit/implicit must be constants. |
| `relaxationFactors` given as a Function1 of time (`U table (...)`) | evaluated at the current time. |
| `$var` lines at keyword position whose variable is undefined, and `${/$LESModel}`-style nested names | skipped with a warning (OpenFOAM skips them silently) / expanded. |
| Lagrangian `normalDistribution` with `mu`/`sigma` | read (v1912's `expectation`/`variance` still work). |
| Reacting parcels with `volumeUpdateMethod constantRho \| constantVolume` | read (v1912's `constantVolume` still works); `updateRhoAndVolume` is refused. |
| `fanPressure` with a `fanCurve` Function1 instead of `file` | read. |
| File names starting with an environment variable (`$FOAM_TUTORIALS/resources/...`) | expanded from the environment. |
| `hConst`/`eConst` with `Tref` and `Href`/`Eref` (Foundation: `hsRef`/`esRef`) | the sensible energy is `Cp (T - Tref) + Href`. Without `Tref` it stays v1912's `Cp T`. |
| Empty lists written as a bare size (`List<label> 0;` in binary `faceZones`) | read. |
| `patchProbes` with one `patch` instead of `patches` | read. |
| `wallShearStress` `writeFields false` | the field is not written; the statistics file still is. |
| `foamChemistryFile "<constant>/<region>/reactions"` in a region | `<constant>` is the case's `constant` directory, as in OpenFOAM. |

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
| `multicomponentFluid` | `reactingFoam` |
| `XiFluid` | `XiFoam` |
| `shockFluid` | `rhoCentralFoam` |
| `multiphaseEuler` | `multiphaseEulerFoam` |
| `incompressibleDenseParticleFluid` | `DPMFoam` |

Other modules (and `foamMultiRun`) are refused; `-solver <application>`
picks an application by hand.

Foundation files that are read:

- `constant/physicalProperties` in place of `transportProperties`
  (`viscosityModel constant; nu ...`) and of `thermophysicalProperties`
  (including `hf` for the formation enthalpy; `hConst`/`eConst` with the
  standard reference only).
- `constant/momentumTransport` in place of `turbulenceProperties`
  (`model`, and `viscosityModel Newtonian`; generalised-Newtonian laminar
  models are refused).
- `system/functions`, used when the controlDict has no `functions` entry.
  `#includeFunc` lines (one line, or an argument list over several lines)
  are skipped with a warning, as for v1912 cases.
- `system/setFieldsDict` in the Foundation form: `defaultValues { field
  value; }` and `zones { name { type box | sphere | cylinder | lookup;
  zoneType cell | face; ...; values { field value; } } }`, read by
  `vela setFields`.
- A transient compressible run of a closed domain needs no pressure
  reference (Foundation's rule; v1912 asks for `pRefCell`/`pRefPoint`).
- Values with units, `nu 0.1 [cm^2/s]`, `omega 1500 [rpm]`, `p 1 [bar]`:
  the value is converted to SI (prefixes k, M, G, c, m, u, n; also `l`,
  `bar`, `atm`, `min`, `h`, `rpm`, `deg`, `%`, `cal`). A unit Vela does not
  know (`CAD`) leaves the entry as written, and reading it then fails.
- Steady runs with their controls in `PIMPLE` (no `SIMPLE` dictionary).
- `fvModels` and `fvConstraints` (constant/ or system/): `semiImplicitSource`
  (`sources`), `meanVelocityForce` and `limitTemperature` become the
  equivalent fvOptions (`cellZone all | <zone>`, `cellSet`, `points`
  selections), `limitPressure` becomes the `pMin`/`pMax`(`Factor`) controls,
  and `radiation` is the radiation model of `constant/radiationProperties`.
  `buoyancyForce`, `porosityForce`, `actuationDisk` (with each cell's
  density, as Foundation), `rotorDisk` (`omega`), `phaseLimitStabilisation`,
  and the constraints `fixedTemperature` and `fixedValue` become their v1912
  fvOptions. A `cellZone { type ...; }` zone generator selects cells:
  `box`, `sphere` (cells on the surface included), `cylinder`,
  `containsPoints`, `lookup`, with `select inside|outside`. Other types
  (clouds, OUForce, volumeBlockage, massSource, ...) are refused.
- OpenFOAM v2012+ fvOptions `selectionMode geometric` (topoSet sources in
  `selection`, short names such as `box` and `cylinder`, actions `use`,
  `add`, `subtract`, `subset`, `invert`, `ignore`): box, rotated box, sphere
  and cylinder sources can move with a `solidBodyMotionFunction`; the cells
  are selected again each time step, as v2412.
- `flowRateInletVelocity` `profile` (laminarBL/turbulentBL) is refused: the
  inlet velocity is uniform, as in v1912.

The Foundation modules' numerics differ from v1912 in places (they are a
rewrite), so a Foundation case run by VelaCFD gives v1912's answer for its
settings, which may differ slightly from the Foundation release's own.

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
- OpenFOAM 13's adjustable time step (the first step is `deltaT` capped by
  `maxDeltaT`, growth at most 1.2 per step) and its Avogadro number
  (6.02214e23; v1912 uses 6.0221417930e23, so gas constants differ by
  3e-7 in every Foundation case).

Other Foundation modules keep v1912's viscous stress form; with a variable
turbulent viscosity OpenFOAM 13's form changes the velocity by up to a few
per cent over a handful of steps.

## v2412-only applications

- **solidFoam** (energy transport in one solid region, the case root, with
  an `heSolidThermo`): `PIMPLE` solves the energy `nCorrectors` times per
  outer corrector with the time step on `maxDi` (no initial adjustment, as
  v2412); `SIMPLE` solves it `nNonOrthogonalCorrectors + 1` times per
  iteration, with an `Euler` ddt term if the schemes ask for one. The thermo
  is corrected after every solution, `betavSolid` is read when present, and
  `fvOptions` apply. A moving mesh (`dynamicMeshDict`, as the movingCone
  tutorial's) is refused; `meshFluxCorrection` is ignored with a notice on a
  static mesh (v2412 stops there). The movingCone mesh held still matches
  v2412's solidFoam to 1e-13 with PIMPLE, SIMPLE and a `betavSolid`.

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
  parcels), also after a restart.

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

Some tutorials differ by a few per cent between VelaCFD and both OpenFOAM
releases after a handful of steps at their own (loose) solver tolerances:
the linear solvers stop after a different number of iterations. With the
tolerances tightened (relTol 0, tolerance 1e-14) the results agree again;
for example rhoSimpleFoam angledDuctExplicitFixedCoeff goes from 7% to
3e-11, and simpleFoam backwardFacingStep2D (strongly stretched cells, GAMG
at relTol 0.1) from 38% to 1e-11.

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
streamline tracks and sampled lines agree to 1e-12.

`tests/multiphase/foundation_compressible_vof_validation.sh` compares
compressibleVoF cases (perfect fluid, `bound`, liquid water, adjustable
time step, cavitating channels with total-pressure inlet and outlet) with results written by OpenFOAM 13 and stored in
`tests/multiphase/data/foundationCompressibleVoF` (`MAKE_REFERENCE=1`
with OpenFOAM 13 sourced writes them again).
