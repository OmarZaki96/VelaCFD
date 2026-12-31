# Function objects

`velaSimple` and `velaPimple` run the function objects of the controlDict
`functions` dictionary, as OpenFOAM does, and write the same files:
tables in `postProcessing/<name>/<startTime>/<file>.dat` and fields in the
time directories. Existing OpenFOAM post-processing scripts and plots work
on VelaCFD output unchanged.

```c++
functions
{
    forces1
    {
        type            forces;
        libs            ("libforces.so");   // accepted and ignored
        patches         (wing);             // names, regular expressions or groups
        rho             rhoInf;
        rhoInf          1.225;
        CofR            (0 0 0);
    }
}
```

The function objects run after every completed time step, after the
solver's own field write, which is when OpenFOAM runs them. In a SIMPLE run
that converges, the convergence write comes first, so `writeTime`
function objects also write at the converged iteration. Evaluation stays on
the GPU; only reduced numbers (force sums, minima, maxima), probe and patch
values, and fields at write times are copied to the host (`fieldMinMax` in
`component` mode copies the vector field).

| Type | Output | Notes |
|---|---|---|
| `forces` | `force.dat`, `moment.dat` | pressure, viscous and total force and moment (about `CofR`); `directForceDensity` integrates a force-per-area field ([details](#forces-and-forcecoeffs)) |
| `rigidBodyForces` | `rigidBodyForces.dat` | OpenFOAM 13 only: the `forces` of a `rigidBodyMotion` body (`body <name>;`) about its origin, in OpenFOAM 13's single-file format (as `forces` in Foundation cases, `forces.dat`) |
| `forceCoeffs` | `coefficient.dat` | Cd, Cs, Cl, CmRoll, CmPitch, CmYaw and the front/rear split |
| `scalarTransport` | the scalar field (default `s`) | passive scalar carried by `phi` |
| `solverInfo` | `solverInfo.dat` | solver, initial and final residual, iterations, convergence per field |
| `residuals` | `residuals.dat` | initial residual per field component (OpenFOAM.org layout) |
| `yPlus` | `yPlus` field, `yPlus.dat` | min, max and mean y+ per wall patch |
| `wallShearStress` | `wallShearStress` field, `wallShearStress.dat` | min and max per patch |
| `wallHeatFlux` | `wallHeatFlux` field, `wallHeatFlux.dat` | min, max and integral per wall patch (compressible solvers) |
| `externalCoupled` | `<commsDir>/<group>/<field>.out`, geometry | exchanges patch values with an external program through files and a lock file ([details](multi-region.md#coupling-with-an-external-program-externalcoupled)) |
| `MachNo` | `Ma` field | compressible solvers |
| `fieldMinMax` | `fieldMinMax.dat` | min and max of each field with their locations |
| `probes` | one file per field | cell value at each point; v2412 cases get v2412's layout (one left-aligned `# Time` header line, left-aligned columns) and `includeOutOfBounds` |
| `surfaceFieldValue` | `surfaceFieldValue.dat` | sums, averages, integrals, min/max and CoV over a patch |
| `fieldAverage` | `<field>Mean`, `<field>Prime2Mean` fields | running time or iteration averages and variances |
| `vorticity` | `vorticity` field | curl U |
| `Q` | `Q` field | 0.5 (tr(G)^2 - tr(G & G)), G = grad U |
| `mag`, `components`, `grad`, `div`, `Lambda2`, ... | fields | [field operations](#field-operations) |
| `turbulenceFields` | `turbulenceProperties:<field>` fields | k, epsilon, omega, nuTilda, nut, nuEff, R, devReff, L, I |
| `volFieldValue` | `volFieldValue.dat` | sums, averages, integrals, min/max and CoV over all cells |
| `sets` | `<set>_<fields>.xy` or `.vtk` per write time | field values along lines and at point clouds (raw or vtk format); scalar, vector and symmetric-tensor fields (such as `turbulenceProperties:R`), with cellPoint tensors transformed at symmetry, symmetryPlane and wedge points as in OpenFOAM |
| `surfaces` | `<field>_<surface>.raw` or `<surface>.vtp` per write time | values on patches and plane cuts (raw or vtk format) |
| `streamLine` | `sets/<name>/<time>/track0_<fields>.xy` or `.vtk` | stream lines from seed points, sampled with cellPoint |
| `wallBoundedStreamLine` | `sets/<name>/<time>/track0_<fields>.xy` or `.vtk` | tracks over wall faces along the near-wall velocity, from patch face seeds |
| `fluxSummary`, `surfaceDistance`, `blendingFactor`, `nearWallFields`, `streamFunction` | tables and fields | [details](#fluxsummary-surfacedistance-blendingfactor-nearwallfields-streamfunction) |
| `vtkWrite` | `.vtu`/`.vtp`/`.vtm` files | [details](#vtkwrite) |
| `ensightWrite` | EnSight Gold `.case` and data files | [details](#ensightwrite) |
| `areaWrite` | area fields as ensight or vtk surfaces | finiteArea solvers only ([finite-area.md](finite-area.md#function-objects-areawrite)) |
| `surfaceCourantNumber` | v2412 area Courant number (log, .dat, field) | finiteArea solvers, v2412 cases ([finite-area.md](finite-area.md#openfoam-v2412-cases)) |
| `energySpectrum` | `<name>/<time>/<name>.dat` | [details](#energyspectrum) |
| `regionSizeDistribution` | `diameter_<quantity>.xy` per write time, `<field>_liquidCore` and `<field>_background` fields | [details](#regionsizedistribution) |
| `stabilityBlendingFactor` | `stabilityBlendingFactor.dat`, `blendedIndicator<field>` at write times | [details](#stabilityblendingfactor) |
| `AMIWeights` | `AMIWeights.dat` and a log table at each write | per `cyclicAMI` pair (owner side): min, max and average of the faces' AMI weight sums (overlap area over face area) and of their neighbour counts, on both sides. The weights come from v1912's own algorithm and face-area intersection, so counts and weight sums match OpenFOAM v1912 (the `.dat` is identical on the snapped pimpleFoam/RAS/propeller interface, where v1912 counts some overlaps twice). Decomposed runs give the statistics of the whole pair and add a `distributed` column (`true` when the pair is split between processors), as v1912. `writeFields yes`, cyclicACMI and cyclicPeriodicAMI patches are refused |
| `mapFields` | `<time>/<mapRegion>/<field>` at write times | volume scalar and vector `fields` mapped onto the mesh in `constant/<mapRegion>/polyMesh`: each cell gets the overlap-volume-weighted average of the cells it overlaps (overlaps below 1e-6 of the cell's volume dropped, as OpenFOAM's meshToMesh), each patch face the overlap-area-weighted sum over the faces of the patch of the same name (OpenFOAM `mapMethod cellVolumeWeight`, `patchMapMethod faceAreaWeightAMI`, `consistent yes`); `correctedCellVolumeWeight` extrapolates each source value to the overlap centroid with its gradient (scheme `grad(<field>)`; for vectors `grad(U) & dx`, as v1912); patches are written as `calculated`; the mapped fields stay in the region for the function objects after it (v2412 `DMD` with `region`; decomposed runs too). Needs `system/<mapRegion>/fvSchemes` and `fvSolution`, as v1912. With `consistent no`, `patchMap (<patch here> <region patch> ...)` pairs patches and the region's `cuttingPatches` take the values of their cells; a region patch in neither is refused (v1912 writes uninitialised memory there). Decomposed runs (the region decomposed with `decomposePar -region`, in any decomposition) map each processor's part of the region from the whole of this mesh, gathered on every processor; the region's processor patches take the mapped values of the cells across them, as v1912. Refused: other map methods (v1912's `mapNearest` crashes), coupled patches. Cells with warped faces are cut about their face centres, so they can differ from OpenFOAM by the warp |
| `sixDoFRigidBodyState` | `sixDoFRigidBodyState.dat` at each write | the `sixDoFRigidBodyMotion` body's centre of rotation, centre of mass, orientation as XYZ Euler angles, velocity and angular velocity (`angleFormat` radians, the default, or degrees), as v1912's library of that name (`libs (sixDoFRigidBodyState)` is accepted). Matches v1912 to about 5e-13 on the sixDoFNewmark and sixDoFCrankNicolson gates (tests/solvers). Any other mesh motion stops the run with an error, as in OpenFOAM |
| `thermoCoupleProbes` | `T` file of bead temperatures (other fields: header only) | compressible solvers: a bead (`rho`, `Cp`, `d`, `epsilon`) at each probe point heated by convection from the fluid (Whitaker sphere correlation) and by `radiationField`; heated over one time step in each step where the object executes or writes, as OpenFOAM v1912; the state is stored in `uniform/functionObjects/functionObjectProperties` for restarts. with `solver` `RKCK45` or `rodas23` Vela takes OpenFOAM's adaptive steps (`absTol`, `relTol`, `maxSteps`, `safeScale`, `alphaIncrease`, `alphaDecrease`, `minScale`, `maxScale`), so the bead temperature carries OpenFOAM's truncation error and matches it to round-off; other solvers integrate to round-off (a notice); `Tinit` is ignored (as in v1912); in decomposed runs each processor integrates its beads and stores all of them in its own `functionObjectProperties`, as v1912; `interpolationScheme cellPoint` interpolates every sampled quantity (T, |U|, rho, kappa = Cp alpha, mu, Cp, G) from cell and boundary values, as v1912 |
| `systemCall` | (commands) | `executeCalls`, `writeCalls` and `endCalls` run in a shell at each execute, each write and at the end, in function-object order; exit codes are ignored; like OpenFOAM v1912, nothing runs (with its warning) for root; in decomposed runs every processor runs every call, as v1912 |
| `setFlow`, `valueAverage`, `writeDictionary`, `Curle`, `randomise`, `columnAverage`, `energyTransport` | fields and tables | [details](#setflow-valueaverage-writedictionary-curle-randomise-columnaverage-energytransport) |
| `psiReactionThermoMoleFractions`, `rhoReactionThermoMoleFractions` | `X_<specie>` fields | [details](#mole-fractions-and-specie-reaction-rates) |
| `psiSpecieReactionRates`, `rhoSpecieReactionRates` | `<type>.dat` | [details](#mole-fractions-and-specie-reaction-rates) |
| `psiReactionsSensitivityAnalysis` | `production.dat`, `consumption.dat`, `productionInt.dat`, `consumptionInt.dat` | chemFoam; [details](#mole-fractions-and-specie-reaction-rates) |
| `XiReactionRate` | `St`, `wdot` fields | XiFoam; [details](#mole-fractions-and-specie-reaction-rates) |
| `extractEulerianParticles` | `lagrangian/eulerianParticleCloud` | [details](#extracteulerianparticles) |
| `cloudInfo`, `dataCloud`, `vtkCloud`, `particleDistribution` | `<cloud>.dat`, `<cloud>_<index>.dat`, `<cloud>_<index>.vtp`, `<field>_<field>.xy` | particle solvers; [details](#lagrangian-clouds) |
| `icoUncoupledKinematicCloud` | `lagrangian/<cloud>` | tracks a kinematic cloud in an incompressible solver; [details](#lagrangian-clouds) |
| `dsmcFields` | `UMean`, `translationalT`, `internalT`, `overallT`, `p` | dsmcFoam; [details](#dsmcfields) |
| `coded` | (what the code writes) | `codeData`, `codeRead`, `codeExecute`, `codeWrite`, `codeEnd` compiled against VelaCFD's interface; [details](coded.md) |
| `readFields` | (none) | loads the listed volume scalar and vector fields from the start time so options can use them (for example `URef` of `acousticDampingSource`); a field without a file is skipped, as in OpenFOAM |

Common controls: `enabled`, `log`, `executeControl`/`executeInterval`,
`writeControl`/`writeInterval` (`timeStep`, `writeTime`, `runTime`,
`adjustableRunTime`, `clockTime`, `cpuTime`, `onEnd`, `none`; the old
`outputControl`/`outputInterval` names are accepted), `timeStart`,
`timeEnd` (each widened by half the time step, as OpenFOAM's timeControl, so
a `timeEnd` equal to the end time still runs there). When the write control
fires on a step the execute control does not, the object executes first
(OpenFOAM v1912/v2412's timeControl; OpenFOAM 13 does not), so for example
Curle with `executeInterval 10` and the default `writeControl timeStep`
writes a fresh row every step. Numbers are written with the controlDict `writePrecision`,
columns padded to `writePrecision + 8` characters, as OpenFOAM. If a table
already exists (a rerun from the same start time), the new one is written
as `<file>_<time>.dat`.

Fields that function objects make (`vorticity`, `Q`, `enstrophy`,
`CourantNo`, `pressure` results, `fieldAverage` means and variances,
`scalarTransport`'s field) can be sampled by the function objects listed
after them (`probes`, `fieldMinMax`, `sets`, `surfaces`,
`surfaceFieldValue`, `streamLine`), as in OpenFOAM: they are computed each
time the maker executes, and written at its write times. As in OpenFOAM
v1912, a probe file of such a field starts in the time directory where the
field is first found (the first time step), not the start time. A field of
the solver with the same name takes precedence.

A function object type that VelaCFD does not implement is skipped and
reported as an `ignored` notice (an error with `-strict`); keywords of the
implemented ones that VelaCFD does not know are reported as `unread`, like
any other case setting ([notices](solvers.md#notices-and-refusals)).
`libs` is accepted. `region` must be the default region, except that
`fieldExtents`, `fieldMinMax`, `probes`, `volFieldValue` and
`surfaceFieldValue` can name the surface-film region of reactingParcelFoam
(they then read the film's mesh and fields, such as `alpha`, `deltaf`,
`Uf` and `phi`, and write to `postProcessing/<region>/<name>`, as the
rivuletPanel tutorial). OpenFOAM v2412's `filmFlux` (no `region`: it finds
the film itself) writes the film's flux per unit film height,
`phi/interpolate(V/magSf)`, as the film-region surface field `result`, which
a film-region `surfaceFieldValue` can then sum over a patch. Options that
would change the computed numbers (scalarTransport `fvOptions` in
compressible solvers, for example) stop the run with a named `unsupported
[...]` error. `#includeFunc` entries are still ignored with a warning.

## forces and forceCoeffs

For the incompressible solvers the pressure is kinematic, so both need
`rho rhoInf;` and `rhoInf`:

- pressure force: sum over the patch faces of (rhoInf p - pRef) Sf
  (`pRef` in pressure units, default 0);
- viscous force: sum of Sf & (-rhoInf nuEff dev(twoSymm(grad(U)))), with
  the boundary gradient of U (normal component from the patch snGrad);
- moments: sum of (Cf - CofR) x f. `CofR` may also be given as `origin` or
  `coordinateSystem { origin ...; }`.

`forceCoeffs` adds `magUInf`, `lRef`, `Aref`, `dragDir` and `liftDir`.
As in OpenFOAM v1912, the axes are roll = `dragDir`, yaw = `liftDir` and
pitch = side = `liftDir` x `dragDir` (an explicit `pitchAxis` is not used),
the coefficients are the force components over 0.5 rhoInf magUInf^2 Aref
(moments also over `lRef`), and Cd(f) = Cd/2 + CmRoll, Cs(f) = Cs/2 +
CmYaw, Cl(f) = Cl/2 + CmPitch (r with a minus sign). Both write their
tables every time they execute, whatever the write control (OpenFOAM v1912
behaviour). `directForceDensity` in `forceCoeffs` is not supported and
stops the run with an error.

`porosity on` adds the force of each porosity model (fvOptions
`explicitPorositySource`, porousSimpleFoam's `porosityProperties` zones;
DarcyForchheimer, fixedCoeff and powerLaw) on the fluid in its cells,
V (Cd & U) with Cd = mu D + rho |U| F as v1912's porosityModel::force, rho
and mu being rhoInf and rhoInf nu in the incompressible solvers and the
density and viscosity fields in compressible ones; moments about `CofR`
from the cell centres. The tables then get a porous column and the log a
`Porous` line, and the totals and coefficients include it.

`binData` with `nBin` > 1 (`direction`, `cumulative`, optional `min` and
`max`) splits the forces into bins along `direction` from the face (and
porous cell) centres: by default from the smallest centre to 1.0001 times
the extent, as v1912. forces writes `forceBin.dat` and `momentBin.dat`,
forceCoeffs `CdBin.dat` ... `CmYawBin.dat`, with v1912's headers (bin
end points) and cumulative sums when asked.

`writeFields true`: forces writes `<name>:force` and `<name>:moment`
(patch face values of the selected patches, porous cell values, zero
elsewhere), forceCoeffs only `<name>:forceCoeff` and `<name>:momentCoeff`
(the same over Aref pDyn and Aref lRef pDyn), at its write times as v1912.
In v2412 cases the names have no `<name>:` prefix unless `useNamePrefix`
is set (`force`, `moment`, ...), and in decomposed runs each processor
writes its own part (processor patches zero), as v2412.
The force and moment fields exist from the start, so probes, patchProbes
and surfaces can sample them every step (vortexShed probes `forces:force`).
Refused in decomposed runs. Both objects set v1912's results (Cd, ...,
`normalForce`, ...) for runTimeControl's average condition.

`directForceDensity yes` (forces): the force per area is the vector field
`fD` (keyword `fD`, default `fD`), as written by dsmcFoam: normal force
Sf/|Sf| (Sf & fD) (reported as pressure), tangential |Sf| fD - normal
(reported as viscous). `p`, `U`, `rho`, `rhoInf` and `pRef` are then not
used. As in v1912, the `fDName` keyword of the dsmcFoam tutorials is not
read either: those tutorials integrate the instantaneous `fD`, not
`fDMean`.

In the compressible solvers (rhoSimpleFoam, rhoPimpleFoam) the pressure is
in Pa and the viscous stress is the compressible model's devRhoReff, as in
OpenFOAM v1912: the pressure force is (p - pRef) Sf and the viscous force
Sf & (-rho (nut + mu/rho) dev(twoSymm(grad(U)))). `rho` may name the
density field or `rhoInf`; `forceCoeffs` always takes `rhoInf` for the
dynamic pressure 0.5 rhoInf magUInf^2, so it needs `rhoInf` either way.

## scalarTransport

Solves ddt(s) + div(phi, s) - laplacian(D, s) = 0 after each time step
(`nCorr` + 1 times, default `nCorr 0`), with `D` constant when given, else
D = `alphaD` nu + `alphaDt` nut (defaults 1). The field is read from the
start time (it must exist) and written with the solver's fields; since the
solver writes before function objects run, the written field is the one
from the previous time step, as in OpenFOAM. Schemes are
`div(phi,<schemesField>)`, `laplacian(D<field>,<schemesField>)` and
`ddt(<schemesField>)`; the solver is `fvSolution/solvers/<schemesField>`,
and `relaxationFactors/equations/<schemesField>` relaxes the equation.
`resetOnStartUp` is honoured. The object's own `fvOptions` entry adds
sources (`== fvOptions(s)`), in the incompressible solvers and interFoam.

In interFoam D is `alphaD` times the mixture's nu plus `alphaDt` nut. With
`phase <alpha>` the two-phase form of v1912 is solved: ddt(s) +
div(alphaPhiUn, s) - laplacian(D pos(alpha - 0.99), s) = alpha fvOptions(s).
v1912 interFoam registers the `phasePhiCompressed` flux `alphaPhiUn` but
never sets it, so it is zero and s is not convected; VelaCFD does the same.
`bounded01` (default true) is refused in this form: set `bounded01 false`,
as the tutorials do. Other interFoam-family solvers refuse scalarTransport.

In the compressible solvers phi is the mass flux and the equation is
ddt(rho, s) + div(phi, s) - laplacian(D, s) = 0 with D = `alphaD` mu +
`alphaDt` rho nut (OpenFOAM's mu + mut); the time scheme is
`ddt(rho,<field>)`.

## solverInfo and residuals

Both report the first solve of each listed field in the time step.
`solverInfo` follows OpenFOAM v1912: columns `<f>_solver`, then
`<f>[x|y|z]_initial`, `_final`, `_iters` for each solved component, then
`<f>_converged` (always `false` for vector fields, as v1912 reports them).
OpenFOAM orders the fields by its hash table; VelaCFD sorts them, which
gives the same order for the common `(p U)` but can differ for other sets,
so read the columns by name.

`writeResidualFields true` makes, at the object's first execution, the
field `initialResidual:<f>` of each listed scalar field (zero, as v1912's)
and writes it (zeroGradient) at write times. As in v1912 it takes b - A x of
the start vector of the field's GAMG or PBiCGStab solves (the solvers that
hand it over) while the solution control's first-iteration flag is set:
in the SIMPLE incompressible solvers (simpleFoam and the steady solvers
sharing its pressure loop) the first non-orthogonal corrector of each pressure solve and all other
solves. Other solvers keep a notice that the fields are not written; vector
fields are refused.

In OpenFOAM v2412 cases the smoothSolver, PCG and PBiCG solves hand the
residual over too, the PIMPLE/PISO incompressible solvers (pimpleFoam,
pisoFoam) keep the flag as v2412's pimpleControl does (set in the first
outer iteration, for its pressure solves only in the first PISO corrector's
first non-orthogonal corrector), and a vector field gives one
`initialResidual:<f><x|y|z>` per solved component.

## yPlus and wallShearStress

`yPlus` works on all wall patches. Where `nut` has a wall function it uses
that function's y+: Cmu^0.25 y sqrt(k)/nu for `nutkWallFunction`, y
u_tau/nu with u_tau iterated from sqrt((nut_w + nu) |snGrad(U)|) by the
wall function's own law for `nutUBlendedWallFunction` and
`nutUSpaldingWallFunction`; elsewhere (laminar runs, other nut conditions)
y sqrt(nuEff |snGrad(U)|)/nu. y is the near-wall distance used by the wall
functions. `yPlus.dat` holds the minimum, maximum and arithmetic mean per
patch.

`wallShearStress` is -(Sf/|Sf|) & devReff = nuEff (n & dev(twoSymm(grad(U))))
on the wall patches, or on `patches` when given; `wallShearStress.dat`
holds the component-wise minimum and maximum per patch.

The Debian OpenFOAM v1912 build computes this product with its defective
`vector & symmTensor` (the result written into the vector's storage, so on
every odd face of a patch y uses the new x, and z the new x and y). With
`VELA_EMULATE_V1912_ALIASING` set, for validation only, Vela repeats that;
the turbulentFlatPlate gate (`tests/solvers/turbulent_flat_plate_validation.sh`)
compares against that build this way.

In compressible solvers (rhoSimpleFoam, rhoPimpleFoam) nu is the wall's
mu/rho and nuEff = mu/rho + nut, and `wallShearStress` is in Pa: (mu + rho
nut) (n & dev(twoSymm(grad(U)))), as OpenFOAM v1912.

## wallHeatFlux and MachNo (compressible solvers)

`wallHeatFlux` writes the field `wallHeatFlux` (W/m², positive into the
fluid) = alphaEff snGrad(he) on the wall patches (or `patches`), alphaEff
the energy variable's diffusivity (alpha = kappa/Cp for the enthalpy,
Cp/Cv alpha for the internal energy; with a RAS model, Cp/Cv (alpha +
alphat), alphat as stored at that time), and `wallHeatFlux.dat` with the
minimum, maximum and integral (W) per patch. With a radiation model the
radiative flux `qr` (or the field named by `qr`) is subtracted. `MachNo` writes `Ma` = |U| / sqrt(gamma
/ psi) on cells and patches. Both need a compressible solver.

## fieldMinMax

`fields`, `mode magnitude` (default: vectors as `mag(U)`) or `component`,
and `location` (default `true`). Values are taken over the cells and the
boundary faces (except `empty` and processor patches); locations are cell
or face centres. Scalars and magnitudes are scanned on the GPU. In
`component` mode a vector is reported the way OpenFOAM v1912 does: the
first vector whose every component is below (or above) the current choice,
cells first and then each patch. VelaCFD writes the fields in name order;
OpenFOAM writes them in the order of its internal hash table, so the rows
(or the column pairs with `location false`) can come in a different order.

## probes

`fields` and `probeLocations`. Each point is assigned the cell that holds
it, a point on a shared face going to the lower cell index as in OpenFOAM;
values are cell values (OpenFOAM's default `interpolationScheme cell`) or,
with `interpolationScheme cellPoint`, interpolated as described under
[cellPoint interpolation](#cellpoint-interpolation); other schemes are
reported as approximated. The files
`postProcessing/<name>/<startTime>/<field>` have OpenFOAM's layout, and
points outside the mesh are marked `# Not Found` and written as -1e+300.

On a moving mesh, `fixedLocations` (default true) finds the cells holding
the points again after each motion, as OpenFOAM's probes::movePoints;
`fixedLocations false` keeps the start cells, so the probes ride with the
mesh (with `cellPoint`, the start mesh's weights are kept, reported as
approximated). `patchProbes` keep their start faces on a moving mesh
(approximated).

## surfaceFieldValue

`regionType patch` (volume fields, `phi`, or another flux the solver
registers: `rhoPhi` of the VOF solvers) or `regionType faceZone` (the
fluxes only, as in OpenFOAM v1912, which stops on volume fields there),
with `name`, `operation`, `fields`, `weightField` for the weighted
operations, and `scaleFactor`. OpenFOAM v2412's `names` (words or quoted
regular expressions) select every matching patch, in patch order, under the
region name `name` or else the first plain word of `names`. faceZone values follow the zone's flipMap
(a flipped face counts with the opposite sign). In a decomposed run, zone
faces on processor boundaries count once, as in OpenFOAM's decomposed run;
zone faces on cyclic patches are left out with an approximated notice.
`regionType sampledSurface` with a `sampledSurfaceDict` of `type
cuttingPlane` (`planeType pointAndNormal`) cuts the mesh as the `surfaces`
cuttingPlane does and takes the cell value on each triangle
(`interpolate false`; `interpolate true` is approximated with the same
cell values, and OpenFOAM v1912's own interpolated values are unreliable:
they turn to garbage after the first write). In a decomposed run, OpenFOAM
v1912 builds the tetrahedra of a processor face from the neighbouring
cell's centre, so the triangles next to processor boundaries overlap and
count on both processors; VelaCFD does the same, so decomposed results
match OpenFOAM's decomposed run (not the serial one).
`regionType functionObjectSurface` with `name <surfaces object>.<surface>`
uses a `plane` or `cuttingPlane` surface that a `surfaces` function object
before it keeps (`store true`), with the cell value on each face; the face
count is OpenFOAM's (triangles with `triangulate true`).
Operations: `none`, `sum`, `sumMag`, `average`, `areaAverage`,
`areaIntegrate`, `min`, `max`, `CoV`, `weightedSum`, `weightedAverage`,
`weightedAreaAverage`, `weightedAreaIntegrate`, `areaNormalAverage`,
`areaNormalIntegrate`, `uniformity`, `weightedUniformity`. Vectors are
treated per component, except the area-normal and uniformity operations,
which use U & Sf. The weight field is a scalar w (w, and w |Sf| for the area
operations) or, as in OpenFOAM v1912, a vector field such as rhoU (|w|, and
w & Sf for the area operations). Uniformity is
1 - sum |w a - m |Sf|| / (2 |m A|), a the area-weighted value, m = sum w a /
A, clipped to [0, 1]. Other region types, other sampled surfaces and
operations are reported as ignored and not run; `writeFields` (surface
files) is ignored.

## patchProbes

`patches` and `probeLocations`: each location moves to the nearest point
of those patches' faces (written in the file headers) and the face's
boundary value is sampled, in the probes layout.

## fieldAverage

`fields ( U { mean on; prime2Mean on; base time; } ... )`. The mean and,
with `prime2Mean`, the variance (a symmTensor for vectors) are updated on
the GPU each time the function object executes, weighted by the time step
(`base time`) or equally (`base iteration`), and written at write times.
A restarted run continues the averages saved at its start time, as v1912
and v2412 do unless `restartOnRestart` (or `restartOnOutput`) is on: each
field's `totalIter` and `totalTime` from
`<start>/uniform/functionObjects/functionObjectProperties` (each
processor's own in decomposed runs) and the means and variances written at
the start time, with the log's `<field>: iters = <n> time = <t>`; a field
without saved state starts again, as does an exact window. A saved average
whose mean file is missing, or one on a `subRegion` surface, is refused.
OpenFOAM Foundation cases start averaging with the run (reported as
approximated).

In cases with an OpenFOAM v2412 banner, `window <w>` with `windowType`
`approximate` (the weight becomes dt/w once the averaging time exceeds the
window) or `exact` (the fields of the steps inside the window are kept and
averaged exactly, as v2412's fieldAverageItem, on a time or iteration
base), `windowName` (the means become `<field>Mean_<windowName>`) and
`useNamePrefix` (`<name>:` before the mean names) follow v2412 (gate
fieldAverage2412, which also continues the case from a restart). An exact window refuses `allowRestart yes` (the
intermediate window fields are not written) and `prime2Mean`; in other
cases `window` stops the run with `unsupported [fieldAverageWindow]`.

With `subRegion <surfaces object>.<surface>` the fields sampled on a stored
surface (a `surfaces` function object with `store true`, before this one)
are averaged per face on the host and written at write times to
`<time>/functionObjectObjects/<surface>/<field>Mean` (polySurfaceScalarField
or polySurfaceVectorField), as v1912; `prime2Mean` is refused there.
`resetOnStartUp` and `resetOnOutput` are not fieldAverage keywords in v1912
and are left unread there too.

## sets

`fields`, `setFormat` (`raw` or `vtk`), `interpolationScheme` and `sets ( <name> {
type ...; axis ...; ... } )`, written to
`postProcessing/<name>/<time>/<set>_<scalar fields>.xy` and
`<set>_<vector fields>.xy` at write times, in OpenFOAM's raw layout. Set
types: `uniform` (`start`, `end`, `nPoints`), `face` (where the line
crosses faces), `midPoint` (the middle of each cell the line crosses),
`midPointAndFace`, `cloud` (`points`) and `cellCentre` (every cell centre,
inside `bounds (min) (max)` if given; `axis` defaults to `xyz`, and its
`distance` is the global cell index); `axis` is `x`, `y`, `z`, `xyz` or
`distance`. As in OpenFOAM v1912, a line set starts at the first face after
`start` (or at `start` itself when it lies on a face of its cell) and, when
`end` is inside the mesh and not on a face, finishes the cell that holds
it, and a uniform point on a face takes the cell the line enters. Values
are cell values (`interpolationScheme cell`) or `cellPoint` values; the
other interpolation schemes are reported as approximated. Other set types and
formats are reported as ignored and not written.

With `setFormat vtk` each set is written as legacy VTK POLYDATA files with
the same names (`<set>_<scalar fields>.vtk`, `<set>_<vector fields>.vtk`):
the sample points (through single precision, as OpenFOAM v1912) and one
`FIELD attributes` array per field, as OpenFOAM v1912 writes them.

In cases with an OpenFOAM v2412 banner the raw output is v2412's buffered
form: one file per set, `<set>_<scalar fields>_<vector fields>.xy`, with the
scalar columns before the vector ones (`formatOptions { raw { buffer false; } }`
is refused). Each set also gives v2412's results, which `valueAverage` and
the other function objects that read results can use: `average(<set>,<field>)`,
`min(...)`, `max(...)` (component by component) and `size(...)` of the
written points, and the same over all sets as `average(<field>)` and so on.

## surfaces

`fields`, `surfaceFormat` (`raw`, `vtk`, `ensight`, `boundaryData` or `none`) and `surfaces ( <name> { type patch;
patches (...); } )` (or the dictionary form `surfaces { <name> { ... } }` of
the v1912 tutorials), written to
`postProcessing/<name>/<time>/<field>_<surface>.raw` at write times: a
`FACE_DATA` header, then the face centre and the patch value of each face
of the listed patches, in OpenFOAM's raw layout. With `interpolate true`
the file has `POINT_DATA`: the patch points, in the order the faces first
use them, with their interpolated point values: each point is interpolated
on the first face that uses it, at the point itself, in the triangle of the
face's fan from its tet base point that holds it (all three weights 1/3 on
a degenerate triangle), as OpenFOAM's sampledPatch. From v2412 the default
`interpolationScheme` is `cellPoint` (v1912: `cell`). `triangulate true` on a
patch surface is reported as ignored (the faces are written whole, as with
v1912's default `triangulate false`).

With `surfaceFormat boundaryData` (v1912's boundaryDataSurfaceWriter, the
input of `timeVaryingMappedFixedValue`) each surface writes
`postProcessing/<name>/<surface>/points` (the face centres, or the surface
points with `interpolate true`) and `<surface>/<time>/<field>`, both as
OpenFOAM lists. Symmetric-tensor fields of turbulenceFields (`R`,
`devReff`) are sampled as face values in raw and boundaryData surfaces
(serial runs); their values on cyclic and other coupled patches are the
evaluated coupled values, as OpenFOAM's field algebra gives them. The
surfaceMountedCube initChannel tutorial's inlet profile (U, R, L, nuTilda
on a cyclic patch) matches v1912 to about 1e-12.

With `surfaceFormat ensight` (v1912's ensightSurfaceWriter; `formatOptions {
ensight { format ascii|binary; collateTimes true|false; } }`, ascii and
collated by default) each surface writes the collated series
`postProcessing/<name>/<surface>/<surface>.case`, `fieldsDict` (the times,
geometry indices and fields, read again when a run restarts),
`data/<index>/geometry` (written again only when the surface was cut anew)
and `data/<index>/<field>` and `time`; uncollated, each write goes to
`<time>/<field>/<surface>.case` with `<surface>.00000000.mesh` and
`<surface>.00000000.<field>`. The part holds every surface point, faces by
size (tria3, quad4, nsided); sampled-plane polygons start where v1912's cut
walk starts them. Patch and plane surfaces on the cavity match v1912 file
for file.

`type patchInternalField` (pisoFoam LES pitzDaily) samples the cells next
to the listed patches, as OpenFOAM v1912's sampledPatchInternalField: each
face's sample point is its centre moved `distance` inwards along the face
normal (`offsetMode normal`, the default) or moved by `offset` (`offsetMode
uniform`), and the face takes the value of the cell that contains it. With
`interpolate true` each such cell is interpolated (cellPoint) at the sample
point of the last face that uses it, every face takes its cell's value, and
the points get inverse-distance averages of their faces' values. Other
offset modes, sample points outside the mesh and decomposed runs are
refused.

`type distanceSurface` (simpleFoam and rhoSimpleFoam squareBend) is the
iso-surface at `distance` from a triangulated surface in
constant/triSurface (`surfaceType triSurfaceMesh`, `surfaceName`, OBJ or
STL), cut exactly as OpenFOAM v1912's default `isoAlgorithm cell`
(isoSurfaceCell): distances from the nearest surface point to the cell
centres and mesh points (signed along the triangle normal with `signed
true`, a zero or negative distance, and always the normal distance for
`distance 0`, which also leaves out cells whose bounding box, grown by a
tenth, does not hold their nearest surface point), each cell split into
face-triangle/cell-centre tetrahedra, and with `regularise` (default true,
or a filter name other than `none`) the v1912 snapping of cut cell centres
and mesh points and removal of dangling triangles. Each triangle takes the
value of the cell it cuts; `store true` keeps it for surfaceFieldValue
`functionObjectSurface`. The triangles, their order and coordinates match
v1912. `interpolate true`, `bounds`, the `point` and `topo` algorithms,
decomposed runs and meshes with coupled patches are reported as ignored
and the surface is not written.

On a moving mesh every surface is cut again on the moved mesh before it
is written, as OpenFOAM's sampledSurfaces::movePoints does.

`type plane` (`planeType pointAndNormal`) cuts the cells as OpenFOAM v1912
selects them (a cell is cut when two of its faces cross the plane; mesh
points within 1e-15 of it count as on it; a plane along cell faces takes
the lower-numbered of the two cells), optionally only the cells whose
centre is in `bounds (min) (max)`: one polygon per cut cell, in cell order, written at its centre with the cell value, exactly
as OpenFOAM v1912 with `triangulate false`. With `triangulate true` (the
default) OpenFOAM splits each polygon into triangles in an order that
follows its internal edge numbering; VelaCFD writes the whole polygons and
reports this as approximated. With `interpolate true` the file holds the
points where the plane crosses mesh edges (cells in order, each cell's
faces in order, each face's edges in vertex order, each point once) with
values linear along the edge between the cellPoint point values; this
matches OpenFOAM v1912 for either `triangulate` setting.

`type isoSurfaceCell` is the cell algorithm of distanceSurface, cut anew at
every write from `isoField`'s cell values and its point values at
`isoValue` (`regularise` as for distanceSurface), and samples cell values
(`interpolate false`); it matches OpenFOAM v2412 (the porousDamBreak
tutorial's free surface). `interpolate true`, `bounds`, `zone(s)` and
meshes with coupled patches or processors are reported and the surface is
not written.

`type cuttingPlane` and `type isoSurface` are OpenFOAM v1912's isoSurface
point algorithm (the signed distance to the plane, or `isoField` at
`isoValue`; isoSurface needs `interpolate true`, as v1912, and is cut anew
at every write from the field and its point values):

- the mesh is split into tetrahedra: for every cut face (a face whose cells
  are on different sides, or with a cut edge), in face order, and every
  face edge, the tetrahedron of the edge's two points, the owner cell
  centre and the neighbour cell centre (the face centre on boundary faces).
  In a decomposed run a processor face uses the neighbouring cell's
  centre, as OpenFOAM v1912 does, so both processors cut the tetrahedra
  between the two cells and the triangles there overlap (with
  `interpolate true`, OpenFOAM also merges the cut points shared by
  processors, which VelaCFD writes once per processor; approximated);
- each cut tetrahedron gives one triangle, or two, written at the triangle
  centre with the owner cell's value;
- with `regularise` (true by default; also a filter name: `none`, or
  `cell`, `diagcell`, `partial`, `full`) cut cells and interior mesh points
  snap: the cut points within half an edge of a cell centre (or of a point)
  that form one connected patch of small triangles, a single triangle, or
  only loose points move to their centre, and every cut point within half
  an edge of a snapped node takes that position;
- the triangle corners are merged within `mergeTol` (default 1e-6) of the
  mesh's bounding-box diagonal, in order of distance from the origin;
  triangles that collapse, and repeated triangles, are dropped;
- with `interpolate true` each point's value is the average over the
  triangle corners merged into it, each linear along its tetrahedron edge:
  cell values at cell centres, cellPoint values at mesh points, patch
  values at boundary face centres (the owner cell's value on `empty`
  patches).

Regularised and unregularised cuts of pitzDaily and of a 3-D cavity
(where interior points snap too) match v1912 point for point. In parallel
runs regularisation snaps no point on a processor boundary, nor across one
(approximated). For cuttingPlane and isoSurface, `bounds`, `zone` and
`zones` are reported as ignored; isoSurface `average true` is not
implemented. The other surface types (`distanceSurface`,
`isoSurfaceCell`, ...) and plane types, and formats other than `raw`,
`vtk`, `ensight` and `boundaryData`, are reported as ignored. `surfaceFormat none` samples without writing: with `store
true` a plane or cuttingPlane is kept for `surfaceFieldValue`
(`regionType functionObjectSurface`, `fluxSummary` `mode
functionObjectSurface`, `fieldAverage` `subRegion`); a `store` given
beside `surfaces` is every surface's default. A surface with `enabled
false` is skipped (not sampled, not written), as v1912. In the OpenFOAM v2412 dialect `type interface` (v2412's geometricVoF sampledInterface, for interIsoFoam and compressibleInterIsoFoam) samples the reconstructed free surface: one polygon per interface cell, cut from that cell's plane and its corners ordered by angle about the cut's centre, as v2412; at each write the interface is first reconstructed again from the end-of-step alpha, as v2412 does (with plicRDF these are the planes the next step starts from). Values are cell values (`interpolate true` is refused, as v2412 has no point sampling for it). `surfaceFormat vtp` is v2412's name for `vtk` (XML PolyData). In the v2412 dialect raw headers separate the column names by one space (`# x y z  p`, `U_x U_y U_z`), as v2412. `sampledTriSurfaceMesh`
(v2412: `meshedSurface`; `surface <file>` in `constant/triSurface`, STL or OBJ, `source cells` or
`insideCells`) samples a triangulated surface with the cell value of each
triangle, faces sorted by region: with `source cells` the cell is, as in
v1912, the one with the nearest centre among the cells whose bounding box
meets the surface's (intersected with the mesh's, grown by half its span
each way and by 1e-6 of its diagonal), which matters where the surface lies
on mesh faces; `insideCells` keeps the triangles whose centre is in a cell.
In decomposed runs the box uses the whole mesh's bounds and each triangle
goes to the processor whose cell is nearest (the lower processor on a tie),
as OpenFOAM; a processor without faces writes its surface means as
`nonuniform 0()`. It is refused with `interpolate true` and `source
boundaryFaces`. `sampleOnExecute` and
`removeFieldsOnExecute` change nothing here (the mesh does not move, and
fields of function objects are recomputed when those run).

With `surfaceFormat vtk` each surface is written to
`postProcessing/<name>/<time>/<surface>.vtp`, an XML PolyData file as
OpenFOAM v1912 writes it: the time value, the points (patch points in order
of first use, plane cut points in the order above, cuttingPlane points by
distance), the polygons (patch faces, plane polygons, cuttingPlane
triangles), and the fields as `CellData` (or `PointData` with `interpolate
true`), scalar fields first, each group by name. Values are single
precision. The data are base64 binary by default, or text with
`formatOptions { vtk { format ascii; } }`. Differences from OpenFOAM
v1912: its binary connectivity array declares four times its real size
(VelaCFD writes the true size, so readers that trust the header work); a
plane polygon may start at a different vertex (same points, same
anticlockwise order about the normal); with `triangulate true` plane
polygons are written whole (approximated); `legacy true` is reported as
approximated (the XML file is written); parallel runs write each
processor's part in turn, repeating points on processor boundaries
(approximated).

## streamLine

`U` (default `U`), `fields`, `trackForward`, `lifeTime`, either
`nSubCycle` or `trackLength` (both is an error, as in OpenFOAM), `setFormat`
(`raw` or `vtk`) and `seedSampleSet` (`uniform` or `cloud`, with `axis`),
written to `postProcessing/sets/<name>/<time>/track0_<scalar fields>` and
`track0_<vector fields>` with the extension of the format. Tracking follows
OpenFOAM v1912 (matched by comparing tracks):

- a particle moves along the unit vector of the cellPoint velocity (reversed
  with `trackForward false`) in straight steps, and is sampled at the start
  of every step;
- in each cell, the first step is 1/nSubCycle of the distance to where its
  line leaves the cell, the next ones keep that length, and step nSubCycle
  goes to the cell face; with `trackLength`, every step has that length and
  is cut at cell faces;
- every step uses one unit of `lifeTime`; a particle reaching a boundary
  face stops there and is sampled once more.

The raw files hold the tracks one after the other, each followed by two
empty lines, in seed order. The vtk files are legacy POLYDATA with one line
per track, coordinates rounded to single precision as OpenFOAM's writer
does. Other seed set types and formats are reported as ignored. Tracks stop
at cyclic patches (reported as approximated). A seed exactly on a cell face
with `nSubCycle 1` stays where it is in OpenFOAM v1912; VelaCFD moves it on.

In parallel runs a particle that reaches a processor face moves on to the
neighbouring processor with its track so far, exactly as if it had crossed
an internal face, so the tracks are the serial ones. Particles move in
rounds (every processor moves its particles, then hands over those at
processor faces; received particles queue in the order of the sending
processors) and a track is kept where its particle stops. The master
writes the tracks of processor 0, then processor 1, and so on, each in the
order its particles stopped. This is the order OpenFOAM v1912 writes them
in (checked with 3 and 4 processors on pitzDaily); it is not the seed order
of a serial run.

In OpenFOAM v2412 cases a sample is kept only where the particle has moved
(v2412 drops repeated positions), and `setFormat vtk` writes v2412's single
XML file `track0.vtp` (binary Float32 points, `Lines` with offsets before
connectivity, scalar fields then vector fields as point data) with no
"Writing data" log lines. v2412's own tracking can end a track a few cells
before VelaCFD's, so tracks longer than two steps (`lifeTime` above 2) are
reported as approximated.

## streamlines (OpenFOAM 13)

In OpenFOAM 13 cases (`#includeFunc streamlinesLine(...)` or `type
streamlines`): `fields`, `U` (default `U`), `writeAge` (default yes),
`direction` (`forward`, `backward` or `both`), `lifeTime`, either
`nSubCycle` or `trackLength`, `interpolationScheme` (`cellPoint`, the
default, or `cell`), a `seedSampleSet` of type `lineUniform`, and
`setFormat vtk`, written to `postProcessing/<name>/<time>/tracks.vtk`
(legacy ASCII POLYDATA: the points as floats, single-point tracks as
VERTICES, the others as LINES, then the age and the scalar fields, then the
vector fields). It follows OpenFOAM 13's streamlinesParticle (matched to
the byte against OpenFOAM 13's tracks):

- particles start at the seeds and are tracked through the tetrahedral
  decomposition of the cells along the unit vector of the interpolated
  velocity, sampled at the start of every step and once more where they
  stop on a wall, symmetry, wedge or open patch; a stagnant particle
  (|U| below machine epsilon) or one that runs out of `lifeTime` keeps its
  samples so far;
- in each cell, the first step is 1/nSubCycle of the distance to the cell
  face along the line, the next ones keep that length, and the last goes
  on to the face; with `trackLength`, every step has that length and is
  cut at cell faces;
- `both` tracks backward first, then forward, and joins each track's two
  parts at the seed; the tracks are written in seed order;
- a track stuck behind its step (OpenFOAM's 48-track limit) gets OpenFOAM's
  "Track got stuck" warning and the step is taken as done, as OpenFOAM
  does.

Decomposed runs track as OpenFOAM 13 does: tracks are numbered by
processor, and a step ends at a processor face. Each processor tracks
in its own cells. It holds those cells and the cells sharing a point
with them, laid out as in the undecomposed mesh, so the tracks are the
same to the byte as tracking on the undecomposed mesh. A particle that
enters another processor's cell is handed on to that processor, and the
master writes the tracks file and the warnings. Memory on each
processor grows with its own cells, not with the whole mesh, and the
undecomposed `constant/polyMesh` is not needed. Cases with cyclic,
cyclicAMI or non-conformal patches, or with
`VELA_STREAMLINES_WHOLE_MESH=1`, track on the undecomposed mesh on the
master instead, which then needs it.

Refused: tracks crossing cyclic or non-conformal patches, processorCyclic
patches, `boundaryRandom` seeds in decomposed runs, `outside yes`, other
seed set types and formats, binary vtk, tensor fields.

## wallBoundedStreamLine

`U` (default `U`, usually a near-wall field made by `nearWallFields`),
`fields`, `trackForward`, `lifeTime`, `setFormat` (`raw` or `vtk`) and
`seedSampleSet` of type `patchSeed` (`patches`, `maxPoints`, `axis`, also
in a `patchSeedCoeffs` sub-dictionary as in the motorBike tutorial),
written like streamLine. Tracking follows OpenFOAM v1912 (matched by
comparing tracks; identical on a graded 3D cavity, 240 tracks):

- every wall face is split into the triangles of a fan from its first
  vertex; values are interpolated with cellPoint in the tetrahedron of the
  cell centre and that triangle;
- a step goes straight along the velocity, minus its component normal to
  the triangle, to the first edge of the triangle it meets, and its start is
  sampled; every step uses one unit of `lifeTime`;
- at a fan diagonal the particle carries on in the next triangle. At a face
  edge it moves to the wall face across the edge if the velocity leads into
  that face; going round the edge through internal faces (to a wall face of
  another cell) uses two units of `lifeTime` per internal face. If the
  velocity does not lead into the new face, the particle carries on over
  the face it came from (one unit of `lifeTime`) if the velocity leads into
  that one, and stops otherwise;
- a particle stops when the velocity is zero or the face across an edge is
  not a wall (patch type `wall`);
- seeds start a tenth of the way from each patch face centre to its cell
  centre, are moved back onto the face's plane and placed in the fan
  triangle holding them (the first one when they lie on a diagonal),
  nudged 1e-8 of the way towards that triangle's vertex off the diagonal;
- with more patch faces than `maxPoints`, the faces (in patch order) are
  shuffled as v1912 does with its Random(0), four passes of swaps with a
  random position, and the first `maxPoints` seed the tracks in that order.

Approximated: when the moved-back seed lies on a fan diagonal of a face
whose cell centre is not straight above the face centre, OpenFOAM picks the
triangle by round-off; VelaCFD's pick can differ, and that track then starts
with a tiny step to the diagonal (or without it). On a 3D pitzDaily with
walls front and back (750 tracks from lowerWall) 741 tracks are identical,
8 differ this way and one differs after bouncing at the step's lip.
Refused: seeds at
selected `points`, decomposed runs,
other seed set types (reported as ignored), `interpolationScheme` other than
`cellPoint` (approximated).

## cellPoint interpolation

As in OpenFOAM v1912 (matched by comparing sampled values, to round-off):

- The value at a mesh point is the average of the values of the cells
  around it, weighted by 1/distance from the point to each cell centre.
  Points on a patch that is not empty and not coupled instead average the
  patch values of the patch faces around them, weighted by 1/distance to
  the face centres.
- Inside a cell, the value is linear on tetrahedra made of the cell centre
  and the triangles of a fan from the first vertex of each face: the cell
  value at the centre, the point values at the vertices.

In parallel runs, points on processor patches add the cells (or patch
faces) of every processor that shares them, so point values are the serial
ones (shared points are matched by their coordinates). Next to cyclic
patches, point values on the coupled boundary only use the cells on this
side; this is reported as approximated.

## vorticity and Q

Both use grad(U) with the case's `grad(U)` scheme and are written at write
times.

## CourantNo, enstrophy and pressure

Fields written at write times, matching OpenFOAM v1912 to round-off:

- `CourantNo`: `Co` = 0.5 sum over the cell's faces of |phi| / V * deltaT,
  with `zeroGradient` patches.
- `enstrophy`: 0.5 |curl U|^2 (grad(U) with the case's scheme).
- `pressure` (incompressible: `rho rhoInf` is required): `mode static`
  writes rhoInf p + pRef, `mode total` rhoInf (p + 0.5 |U|^2) + pRef,
  `staticCoeff` and `totalCoeff` divide (that - pInf) by 0.5 rhoInf |UInf|^2.
  Default names are `static(p)`, `total(p)`, `static(p)_coeff` and
  `total(p)_coeff`, or `result`. The static modes never read `U`, so its
  name is not checked there (bump2D gives `U UInf`).

In the compressible solvers (mass flux phi): `CourantNo` divides |phi| by
rho; `pressure` writes p itself for `mode static` and p + 0.5 rho |U|^2 for
`mode total` with `rho rho` (the density field; `rho rhoInf` uses rhoInf),
and `mode isentropic` writes p (1 + (gamma-1)/2 Ma^2)^(gamma/(gamma-1)) +
pRef, Ma = |U| / sqrt(gamma p / rho) with the thermodynamic density
(default name `isentropic(p)`);
`PecletNo` uses mu/rho + nut interpolated to the faces, times rho
interpolated.

## Field operations

Each computes a field at execute times, which the function objects after
it can sample, and writes it at write times, with OpenFOAM v1912's names,
dimensions and patch types:

| Type | Result | Notes |
|---|---|---|
| `mag`, `magSqr` | `mag(<field>)`, `magSqr(<field>)` | `field` scalar or vector |
| `components` | `<field>x`, `<field>y`, `<field>z` | `field` a vector field |
| `add`, `subtract` | `add(<a>,<b>,...)`, `subtract(...)` | `fields` of one type; `result` renames |
| `grad` | `grad(<field>)` | vector (of a scalar or of the flux `phi` and other surfaceScalarFields: sum of Sf phi over the cell's faces / V, as OpenFOAM v2412) or tensor (of a vector), `extrapolatedCalculated` patches |
| `div` | `div(phi)`, `div(<vector field>)` | of the flux, or of a vector field (also one written by an earlier function object, e.g. `lambVector`) with its `div(<field>)` scheme (`Gauss linear`); patch values from the owner cells |
| `Lambda2` | `Lambda2` | minus the middle eigenvalue of S&S + W&W, S and W the symmetric and skew parts of grad U (v2412 and later: the middle eigenvalue itself, of symm(S&S + W&W) by v2412's symmTensor eigenvalues) |
| `flowType` | `flowType` | (\|D\| - \|W\|)/(\|D\| + \|W\| + SMALL) of D = symm(grad U), W = skew(grad U): 1 shear/strain, 0 simple shear, -1 rotation |
| `relativeVelocity` (v2606) | `U_relative` (`result`) | U - Omega ^ (C - origin) in rotating cells, `backgroundMode` zero, `specified` (`refVelocity`) or `copy` elsewhere, zeroGradient patches. `rotationMode specified` (origin, normalised axis, omega/rpm/n, zones by name, regular expression or key), `MRF` (the MRF zones), or `solidBodyRotation`: the solidBody `rotatingMotion` of `constant/dynamicMeshDict` (Omega = omega(t) times the axis as written, not normalised), in the cells of its `cellZone`, every cell without one; refused with a `cellSet` selection, in `-postProcess` mode and in solvers that do not move the mesh |
| `lambVector` | `lambVector` | (curl U) ^ U |
| `PecletNo` | `Pe` (surfaceScalarField) | \|phi\| / (\|Sf\| nuEff_f deltaCoeff), nuEff = nu + nut linearly interpolated, deltaCoeff = 1/\|d\| |
| `writeCellCentres` | `C`, `Cx`, `Cy`, `Cz` | face centres on patches |
| `writeCellVolumes` | `V` | 0 on patches |
| `turbulenceFields` | `turbulenceProperties:<f>` | see below |
| `derivedFields` | `rhoU`, `pTotal` (`derived (...)`) | rho U and p + 0.5 rho \|U\|^2 with the field rho; without one rhoRef U and rhoRef (p + 0.5 \|U\|^2) (`rhoRef`, default 1) |

`log` and `pow` (OpenFOAM v2412): `scale log(max(<field>, clip)) + offset`
(`clip` at least 1e-15, its default) and `scale pow(<field>, n) + offset` of
a scalar field, `calculated` patches, result `log(<field>)`/`pow(<field>)`
or `result`; `checkDimensions false` keeps the field's dimensions for `log`
(they must be none otherwise) and allows the offset on a dimensioned `pow`.

`multiply` (`fields (a b ...)`, `result`) multiplies the fields in turn
with OpenFOAM v2412's rules and log lines: a scalar times a scalar, vector
or tensor, and a vector times a vector (the outer product, a tensor); other
combinations are refused. Its operands can be results of earlier function
objects.

`turbulenceFields` writes any of `k`, `epsilon`, `omega`, `nuTilda`, `nut`,
`nuEff`, `R`, `devReff`, `L` and `I` of the RAS model. The model's own fields
keep their boundary types; for k-epsilon models omega = epsilon/(Cmu k) and
nuTilda = k/omega take epsilon's, `R` = 2/3 k I - nut dev(twoSymm(grad U))
takes k's, and `devReff` = -nuEff dev(twoSymm(grad U)), `L` = Cmu^0.75
k^1.5/epsilon and `I` = sqrt(2k/3)/max(|U|, sqrt(2k/3)) are `calculated`
(Cmu = 0.09), all as OpenFOAM v1912. For k-omega models epsilon = Cmu k
omega keeps omega's boundary types (approximated). OpenFOAM v2412 also
estimates k and epsilon of Spalart-Allmaras (cases with a v2412 banner):
k = cbrt(fv1) nuTilda sqrt(2/Cmu) |symm(grad U)| and
epsilon = sqrt(fv1) (sqrt(Cmu) k)^2 / (nuTilda + nut), with `calculated`
patches, and adds SMALL to the denominators of `L` and `I` (v1912 too).
`mag` and `magSqr` also take the symmetric tensors turbulenceFields writes
(`turbulenceProperties:R`): sqrt(t && t).

## Wall heat transfer in icoReactingMultiphaseInterFoam (OpenFOAM v2412)

`wallHeatFlux` (`patches`, `qr`) and `multiphaseInterHtcModel` (`field T`,
`patches`, `htcModel fixedReferenceTemperature` with `TRef`, or
`localReferenceTemperature`, `qr`) work on icoReactingMultiphaseInterFoam's
T, which has no fluidThermo. Both take v2412's
`multiphaseInterSystem::kappaEff(patchi)` = kappa + Cp mut/Prt of the
mixture on the faces: `wallHeatFlux` = kappaEff snGrad(T) - qr, and
`multiphaseInterHtcModel(T)` = (kappaEff snGrad(T) + qr) / (Tref - Tw +
ROOTVSMALL). As in v2412, `wallHeatFlux` reports its min/max/integ rows at
every execute and only writes the field at write times.
`externalWallHeatFluxTemperature` with `kappaMethod fluidThermo` uses the
same kappaEff.

## momentumError and exprField (OpenFOAM v2412)

`momentumError` writes `momentError` = div(phi, U) + grad(p) +
divDevRhoReff, the residual of the steady momentum equation, with the
divDevRhoReff of the run's model (- div(nuEff dev2(T(grad U))) -
laplacian(nuEff, U), times rho in compressible solvers) and the case's
`div(phi,U)`, `grad(p)`, `div((nuEff*dev2(T(grad(U)))))` and
`laplacian(nuEff,U)` schemes, as v2412's incompressible/simpleFoam/airFoil2D
tutorial. Its boundary values are those of the terms (grad(p) corrected by
each patch's snGrad). `p`, `U` and `phi` name other fields. With
`cellZones` (names or regular expressions) and `nLayers` it is computed on
a sub-mesh, as v2412's zoneSubSet: the zones' cells grown by nLayers layers
of face neighbours, with the fields' cell, face and patch values copied and
the exposed faces in an empty patch (so the terms see nothing there). It
writes `momentErrorMap`: the result on the zones' cells, zero elsewhere and
in the added layers (rhoSimpleFoam/aerofoilNACA0012 matches v2412 to
2e-13). The sub-mesh helper (`src/functionObjects/zone_sub_mesh.hpp`)
serves other function objects too; decomposed runs and sub-meshes that cut
a coupled patch are refused.

`exprField` makes a field from an expression of the run's fields, in the
expression language of setExprFields (`pos()`, `mag`, `magSqr`, `vector(...)`,
`variables`, ...) plus `cellZone(<name>)` selections: `action new` (the
default) creates `field` with zeroGradient patches, dimensionless unless
`dimensions` is given; `action modify` sets an earlier exprField's field
from the expression in the cells where the logical `fieldMask` holds and
logs "set N of M values". It is evaluated at execute times and again at
write times, as v2412 (compressible/rhoSimpleFoam/squareBend's total
pressure). Refused: modifying the solver's own fields, `autowrite true`,
`store false`, `functions<...>` entries and logical results.

`syncObjects` exchanges the database values of `mappedMixedField`
couplings with `sampleDatabase true` between the worlds of a multi-world
run after each time step (see [parallel.md](parallel.md)); `root` is
refused.

`Lambda2` is computed exactly. The Ubuntu OpenFOAM v1912 package's own
`Lambda2` differs from the exact value in part of the cells of 2D cases
(its eigenvalue solver), so the validation compares VelaCFD's field with
the eigenvalues of OpenFOAM's `grad(U)` instead.

## volFieldValue

`regionType all`, or `regionType cellZone` with `name` (other region
types stop the run), `fields`, `operation`
(`sum`, `sumMag`, `average`, `volAverage`, `volIntegrate`, `min`, `max`
(component by component for vectors), `CoV`, `weightedSum`,
`weightedAverage`, `weightedVolAverage`, `weightedVolIntegrate` with
`weightField`, `none`) and `scaleFactor`, written to `volFieldValue.dat`
in OpenFOAM v1912's layout. `writeFields true` is reported as ignored.

## ddt, ddt2, zeroGradient, surfaceInterpolate, flux

- `ddt` (`field`): `ddt(<field>)`, the field's time derivative with its
  `ddtSchemes` entry (`Euler`, `backward`, `steadyState`; `CrankNicolson`
  is refused), on cells and patch values alike, `calculated` patches.
- `ddt2` (`fields`): `magSqr(ddt(<field>))`, or `mag(ddt(<field>))` with
  `mag true` (`result` with `@@` for the field name), logging the cell
  average at each execute.
- As in OpenFOAM, a field without an old time in the solver (p in the
  incompressible solvers, function-object fields) gets one when first
  asked for, so its first derivative is zero. Both are refused with
  `-postProcess`, as OpenFOAM does.
- `zeroGradient` (`fields`): `zeroGradient(<field>)`, the cell values with
  `zeroGradient` patches.
- `surfaceInterpolate` (`fields ((p pf) (U Uf))`): linear face values
  (other interpolation schemes are refused).
- `flux` (`field U`): `interpolate(U)` = linear U & Sf (`rho none` only).

## continuityError and timeInfo

`continuityError` writes `continuityError.dat` at each write: local =
deltaT times the volume average of |div(phi)|, global = the same without
the magnitude, and their running sum over the write times, as OpenFOAM
sums it (incompressible solvers). In v1912 and v2412 cases the sum is kept
in the state dictionary and carried on by a restart (gate
`valueAverageRestart2412`). `timeInfo`
writes `timeInfo.dat` with the CPU time and whole seconds of wall time
since the start of the run. With `perTimeStep true` it adds the CPU and wall time
of the step (cpu/step, clock/step) as v1912.

## pointHistory and writeFreeSurface

The interface tracking library's objects (`interfaceTrackingFvMesh`).
`pointHistory` (`refHistoryPoint`, `fileName`) follows the mesh point
nearest `refHistoryPoint` (the first of equally near ones) and writes its
position at the start and after every time step to
`history/<startTime>/<fileName>` (tab separated, 12 significant digits), as
v1912; `historyPointID` and decomposed runs are refused. `writeFreeSurface`
writes the free-surface control points at write times as legacy VTK
vertices, `<time>/freeSurfaceControlPoints.vtk` (writePrecision), and needs
an `interfaceTrackingFvMesh`. Validation: contactAngleCavity, its sloshing
variant and its restart (tests/solvers/compare_history.py).

## sizeDistribution

The reactingEulerFoam function object of reacting Euler cases with a
population balance (`populationBalance <name>`): the size groups' number
concentrations `N_i = sum(V f_i alpha / x_i)/sum(V)` over `selectionMode
cellZone` (`cellZone <zone>`) or `all`, written to `<name>.dat` as
`functionType numberDensity` (`N_i/delta_i`), `volumeDensity`
(`N_i x_i/delta_i`), `numberConcentration` (`N_i`) or `moments` (orders 0
to `momentOrder`), over `abszissaType diameter` or `volume` (`delta_i`
from the class boundaries), with `normalize` dividing by the sum of `N_i`
(or of `N_i x_i`). As in v1912 the two header lines are written again
before every row, and an empty `<name>_<startTime>.dat` is made next to the
table. Decomposed runs gather the cells in processor order. Gate:
bubbleColumnPolydisperse in
`tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh`.

## phaseForces

The reactingEulerFoam function object of reactingTwoPhaseEulerFoam cases
(`phase <name>`): at write times, the interfacial force densities the phase
receives, for the models its pair has, as `dragForce.<phase>` (blended K
times the velocity difference), `virtualMassForce.<phase>` (blended K times
the difference of the phases' DUDt), `liftForce.<phase>`,
`wallLubricationForce.<phase>` and `turbulentDispersionForce.<phase>`
(the blended force of the pair, plus for the stored pair's first phase and
minus for the other; v1912 orients the blended force by the table's first
phase, so naming a pair the other way round flips these fields, as it flips
the lift itself). Fixed-flux boundary faces of the pair's first phase are
zero. reactingMultiphaseEulerFoam cases: the same for a phase that is in
one phase pair; a phase in more than one pair is refused, because v1912's
constructor creates each field once per pair and replaces the previous one,
so the field it writes is never updated (it writes zero fields). Gates:
bubbleColumnLiftSwapped(Face), bubbleColumnDispersionSwapped(Face) in
`tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh`;
bubbleColumnLiftForces, bubbleColumnDispersionGosman in
`tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh`.

## runTimeControl

Ends the run after the time step in which its `conditions` hold, writing
the fields of that time. Conditions with the same `groupID` must all hold;
each group, and each condition without one, ends the run on its own.

- `equationInitialResidual`: `fields`, `value`, `mode minimum` (the first
  solve's initial residual of the step, the largest component for vectors,
  below `value`) or `maximum` (above). Checked from time index 3.
- `equationMaxIter`: `fields`, `threshold` (more iterations than that).
  Checked from time index 2.
- `maxDuration`: `duration` in whole seconds of wall time.
- `minTimeStep`: `minValue` (deltaT below it).
- `average`: `functionObject`, `fields` (its results, such as forceCoeffs'
  `Cd`), `tolerance`, optional `window` with `windowType` (none, approximate
  or exact) and `nIterStartUp` (10): holds once every result is within
  `tolerance` of its time average, after `nIterStartUp` + 1 calls. The
  averages follow v1912 exactly, including its approximate window (whose
  total time grows twice per step) and its exact-window sum. A v1912
  restart whose start time holds the object's state is refused (unless
  `resetOnRestart`). In OpenFOAM v2412 cases the averages are v2412's
  (valueAverageBase: the total time grows once per step, `tolerance`
  optional; the means are the control's results `<field>Mean`, shared by
  its conditions; vector results and an exact window's stored entries
  rounded to `writePrecision`), with v2412's report in the log, and a
  restart carries on each condition's state and the means (with
  `resetOnRestart` only `iter` is kept, as in v2412). A satisfied
  condition without a `groupID` skips the later conditions of the step.

`satisfiedAction setTrigger` with `trigger` sets the function objects'
trigger index instead of ending the run (it only grows; the control then
stops; in v2412 its conditions reset and it runs again from the next step,
writing `active 0` and `canRestart 1` to its state), and any function object with `triggerStart` (optional `triggerEnd`)
and `controlMode` trigger, timeOrTrigger or timeAndTrigger runs according
to it from the same time step, as v1912. The index is written as
`triggerIndex` in `uniform/functionObjects/functionObjectProperties` and
read back on a restart. `nWriteStep` is refused.

The time index counts from the case's first time, so a restarted run checks
from its first step. Other condition types are refused.

## fieldExtents, histogram and fieldValueDelta

- `fieldExtents` (`fields`, `threshold`, `referencePosition`,
  `internalField`, `patches`): per field, the box of the cell centres (and
  of each patch's face centres) where the field (a scalar's signed value, a
  vector's magnitude) reaches `threshold`, relative
  to `referencePosition`; (0 0 0) twice where none does. One row per
  field, fields in sorted order, as OpenFOAM v1912.
- `histogram` (`field`, `nBins`, optional `min` and `max`, `setFormat
  raw`): `<field>_<field>.xy` in a directory per write time, with the bin
  centres, the bins' volume fractions and cell counts. The bin of a value
  is (value - min)/width truncated towards zero, so values up to one width
  below `min` count in the first bin (as v1912); others outside the range
  are left out. In a v2412 case (`model equalBinWidth` with `nBins`,
  optional `min`/`max`, or `model unequalBinWidth` with `ranges`): one
  `histogram.dat` table, a row per bin (time, |bin centre|, cell count,
  volume fraction), no rows when no cell is binned; with only `max` given
  `min` is 0, as v2412.
  are left out.
- `interfaceHeight` (OpenFOAM v2006 and later; `locations`, `alpha`,
  `liquid`, `direction`, `interpolationScheme` cell or cellPoint): along a
  line through each location in the gravity direction (or `direction`),
  the integral of alpha (or 1 - alpha when `liquid` is false) over a
  midPointAndFace sample set, in `height.dat` (hB above the boundary, hL
  above the location) and `position.dat` (the interface point), laid out
  as v2412 writes them (gate `interfaceHeightV2412`). As OpenFOAM, its own
  `writePrecision` is not read. In a decomposed run each processor
  samples its own part of the line (processor faces end its segments) and
  the heights are reduced as OpenFOAM reduces them.
- `fieldValueDelta` (`operation` add, subtract, min, max or average;
  `region1`, `region2`: surfaceFieldValue or volFieldValue dictionaries):
  combines the two results of each field. The regions write their own
  tables under `<name>.region1` and `<name>.region2` (a volFieldValue
  region without a header and with right-aligned times, as v1912).
- `multiFieldValue` (OpenFOAM v2412; `operation` sum, add, subtract, divide,
  cmptDivide, min, max or average; `functions`: function object
  dictionaries with scalar or vector results, such as surfaceFieldValue
  and volFieldValue, each optionally with `resultFields`): runs the
  functions at its own write times and combines their result entries in
  turn (entry i of every function), writing `multiFieldValue.dat` with one
  `Group<i>` column per entry. A function's entries are its results grouped
  by type (scalars first when its first result is a scalar), as v2412 lists
  them; vector results take writePrecision significant digits, as v2412
  reads them back. divide divides by |value| + SMALL, cmptDivide each
  component by itself ± SMALL. `writeToFile no` (any function object)
  writes no table.

## limitFields, reference, momentum, abort, setTimeStep and other utilities

- `limitFields` (`fields`, `limit` min, max or both, `min`, `max`): clips
  scalar fields in place, cells and boundary values alike (a fixed value
  outside the range is clipped too), and scales vector cell values so that
  their magnitude is in range, then evaluates their boundary conditions
  (fixed values keep theirs), as v1912. With
  `-postProcess` the limited fields are written back to the time directory.
- `reference` (`field`, `result`, `scale`, `offset`, `position`,
  `interpolationScheme` cell or cellPoint): scale*(field - ref + offset)
  on cells and boundary faces (`calculated`). As v1912, ref is the value
  sampled at `position`, or zero when there is none; `refValue` is ignored
  (with a notice) unless it is `sample`.
- `momentum`: `momentum.dat` with sum(rho U V) over the mesh and its volume,
  rho = `rhoRef` (default 1) in incompressible solvers and the density
  field in compressible ones. Only `regionType all`. With `cylindrical
  true` (`origin`, `rotation`/`e3` of a cylindrical system) the header
  names origin and axis and each row adds the angular momentum
  (momentum_r momentum_rtheta momentum_axis), the velocity rotated into the
  local frame of each cell centre times rho V, as v1912. Rows and the log
  come at each execute, as v1912. `writePosition` writes
  `momentum:cyl_r`, `momentum:cyl_theta` and `momentum:cyl_z` (radius,
  angle, axial position of cells and boundary faces); like v1912,
  `writeMomentum` and `writeVelocity` write nothing.
- `abort` (`file`, default `$FOAM_CASE/<name>`; `action` nextWrite,
  writeNow or noWriteNow): ends the run when the file appears. As v1912 the
  file is deleted at the start and at the end, it is looked for after every
  time step, and the action takes effect from the following step: writeNow
  and noWriteNow run one more time step and stop with or without writing
  the fields, nextWrite stops at the next write time. All solvers honour it
  (and runTimeControl).
- `setTimeStep` (`deltaT`, a Function1 of time; needs `adjustTimeStep
  yes`): every time step is deltaT(t), replacing the solver's Courant-number
  step and its adjustment to write times, as v1912 (so adjustableRunTime
  writes fall on the first step past each write time). As v1912 it acts
  at most once per time index: the first step keeps the solver's own
  initial step when that one was set from a Courant number.
- `timeActivatedFileUpdate` (`fileToUpdate`, `timeVsFile ((t "file")
  ...)`): copies the file of the last time reached onto `fileToUpdate`, at
  the start and after each time step that reaches the next entry, as v1912.
- `fieldCoordinateSystemTransform` (`fields`, `coordinateSystem` with an
  axes rotation, or `type cylindrical` with the local frame of each cell
  and boundary face centre): `<field>:Transformed`, vectors in the local
  axes (scalars copied); `processorField`: `processorID`, each cell's rank;
  `removeRegisteredObject`: accepted, nothing to do.
- `heatTransferCoeff` (compressible solvers; `field T`, `patches`,
  `htcModel` fixedReferenceTemperature with `TRef`, or
  localReferenceTemperature): q / (Tref - Tw) on the patches, q the wall
  heat flux as `wallHeatFlux` computes it and Tref TRef or the wall cell's
  temperature, as v1912. The ReynoldsAnalogy model is refused.
- `proudmanAcousticPower` (`alphaEps`, default 0.1; `rhoInf` and `aRef`
  in incompressible solvers): `<name>:P_A` = alphaEps rho epsilon Mt^5
  with Mt = sqrt(2k)/a, and `<name>:L_P` = 10 log10(P_A/1e-12). In
  compressible solvers rho is the density field and a = sqrt(gamma/psi);
  with k-omega models epsilon = 0.09 k omega.
- `DESModelRegions` (SpalartAllmaras DES, DDES and IDDES): a field named
  after the function object, 1 in the cells where the DES length scale is
  below the wall distance (the LES region) and 0 elsewhere, and
  `DESModelRegions.dat` with the LES and RAS shares of the volume in per
  cent (time as a number), as v1912. Boundary values are 0 on walls and 1
  elsewhere, as v1912 writes them. The kOmegaSST DES models are refused.
- `DMD` (OpenFOAM v2412, `DMDModel STDMD` only): streaming total dynamic
  mode decomposition of one field (`field`, optionally on one `patch`),
  with `maxRank`, `nGramSchmidt`, `fMin`/`fMax`, `nModes`, `modeSorter`
  (`firstSnapshot`, `kiewat`, `kouZhang`) and `executeInterval`. It writes
  `dynamics_<field>.dat` and `filtered_dynamics_<field>.dat` (frequencies,
  magnitudes, amplitudes and eigenvalues, as v2412 pads them), the mode
  fields `modeRe_<i>_<field>_<name>`/`modeIm_...` and the first snapshot
  `snapshot0_<name>_<field>` in the start-time directory, with v2412's
  linear algebra (Householder QR with pivoting, pseudo-inverse with
  tolerance 1e-5, the EISPACK eigen solver) in the same operation order.
  Results are identical to v2412 on the same input fields; DMD amplifies
  round-off, so runs whose fields differ in the last digits can give other
  amplitudes and mode order. With `region <name>` it reads the fields that
  a `mapFields` object before it maps onto that region (`mapRegion`), as
  v2412 keeps them in the region, and writes its tables under
  `postProcessing/<name>` and its fields in the region's time directories.
  On its first compression v2412 reads one value past its eigenvalue list
  (heap memory); VelaCFD takes it as zero, which the packaged v2412 also
  finds for some `maxRank` values only, so with others the results differ
  by ~1e-11. Fields: volume scalars and vectors, `fieldAverage`'s
  `<field>Prime2Mean` (symmTensor) and `yPlus`. Decomposed runs follow
  v2412: every processor holds its own rows (a processor without cells or
  faces of the patch one zero row), the sums go over OpenFOAM's tree
  communication and Rx is v2412's parallel direct TSQR with
  `nAgglomerationProcs` (default 20); each processor writes its own
  snapshot0 and mode fields (results identical to v2412's decomposed run).
  Other DMD models, moving meshes and constraint patches are refused.

## fluxSummary, surfaceDistance, blendingFactor, nearWallFields, streamFunction

- `fluxSummary` (`mode faceZone` with `faceZones (...)`, or
  `faceZoneAndDirection` with `faceZoneAndDirection ((zone (x y z)) ...)`;
  `scaleFactor`, default 1; `tolerance`, default 0.8): `<zone>.dat` with the
  zone's total area and the positive, negative, net and absolute flux of
  `phi` (volumetric or mass), times `scaleFactor`. In faceZone mode faces
  count with the zone's flip map; with a direction a face counts positive
  when the cosine between its normal and the direction is above
  `tolerance`, negative otherwise, as v1912. The time column is a plain
  number. With `mode functionObjectSurface` (or `surface`) and `surfaces
  (<surfaces object>.<surface> ...)`, the flux through stored surfaces is
  the sampled `phi` vector field (for example `rhoU` of derivedFields)
  dotted with the face area vectors, unflipped, and the header names the
  surface, as v1912. The cellZone and surfaceAndDirection modes are refused.
- `surfaceDistance` (`geometry { <name> { type searchableBox; min ...;
  max ...; } <name> { type searchableSphere; centre ...; radius ...; } }`,
  `calculateCells`, default yes): `surfaceDistance` field, the distance
  from cell centres and boundary face centres to the nearest surface
  (inside a box: to its nearest face). As v1912 every surfaceDistance
  object shares that one field, and `calculateCells no` leaves the cell
  values alone. Other geometry types are refused.
- `blendingFactor` (`field`, `phi`, `result`, `tolerance`):
  `blendingFactor(<field>)` and `blendingFactor.dat` (cells using scheme
  1, scheme 2 and blended). For `CoBlended` the factor of a cell is 1 -
  the smallest face blending factor of its faces, from that step's deltaT
  and flux. On a `DEShybrid` scheme the field is the minimum of the
  scheme's face factor over each cell's faces: v1912 takes the internal
  faces and writes 1 - minimum; v2412 also takes coupled and boundary
  faces (whose factor comes from the patch values, with the LES delta at
  SMALL) and writes the minimum. The cells below `tolerance` (default
  1e-3), above 1 - `tolerance` and between are counted, as OpenFOAM. For
  schemes that do not blend, as OpenFOAM, the factor is 0 everywhere
  (zeroGradient patches) and every cell counts as scheme 1; `localBlended`
  and the other blended schemes are refused.
- `nearWallFields` (`fields ((U UNear) ...)`, `patches`, `distance`):
  copies of the fields whose values on the selected patches (written as
  `calculated`) are the cellPoint values at `distance` inside the domain
  along the inward face normal from each face centre, tracked through the
  cells and stopped at the boundary; other patches keep the source field's
  conditions, as v1912. In decomposed runs the tracks go on across processor
  patches.
- `streamFunction` (`phi`, `result`): the 2-D stream function, a
  `pointScalarField` with the dimensions of `phi` (flux per unit depth):
  zero at the first point of the first boundary face without flux, and
  changing by the flux of each face along the mesh edges, as v1912. Needs
  a 2-D mesh (an `empty` direction); serial runs only (v1912's decomposed
  result is not a stream function: the processors' values are offset from
  each other, and the offset varies within a processor).

## vtkWrite

`vtkWrite` (`fields`, `format` binary or ascii, `internal` and `boundary`
yes/no, `patches`, `interpolate`, `writeIds`, `precision`, default the
controlDict `writePrecision`) writes the cells and the patches as VTK XML
files, laid out as OpenFOAM v1912:
`postProcessing/<name>/<case>_<time index>.vtm` (time index as eight
digits) referring to `<case>_<index>/internal.vtu` and
`<case>_<index>/boundary/<patch>.vtp`, with `boundary.vtm` next to them and
`<case>.vtm.series` listing the times written by the run. Data are Float32
(points, cell values; point values with `interpolate yes`, cellPoint
weights inside and inverse-distance face-to-point weights on the patches),
Int32 connectivity and ids (`cellID`, `patchID`), scalar fields before
vector fields, each sorted by name. In `-postProcess` the time index is
the one in `<time>/uniform/time`, else the position in the list of times.
Hexahedra, prisms, pyramids and tetrahedra are written as VTK cells with
the vertex order OpenFOAM uses; every other cell (including v1912's
degenerate-hexahedron wedges) as a VTK polyhedron: its sorted unique
points, and `faces` / `faceoffsets` face streams (each face as stored for
the owner, reversed for the neighbour), as v1912 does without `decompose`
(`decompose true` with polyhedra, polyhedra in decomposed runs and the
legacy format are refused). `selection` writes a subset of the cells, as
v1912: its entries apply topoSet cell sources (`source box`, `sphere`,
`cylinder`, ... or the full `boxToCell` names, keys in the entry or in
`sourceInfo`) in order with `action` use (clear, then add), add,
subtract, subset (intersect) or invert; the output is the mesh subset
(cells, used points and internal faces in original order, each cell's
faces in its original order, every original patch with its kept faces,
exposed faces left out), point values interpolated on the subset (serial
runs only). Point values (here, in ensightWrite
`nodeValues` and in cellPoint sampling) apply v1912's point constraints:
on symmetry and symmetryPlane patches the mean of the value and its mirror
image, on wedge patches the projection onto the wedge plane, and the
combined constraint on the edges between patches. `fields` may hold regular expressions, which select every volume
field of the run whose whole name matches; OpenFOAM's incompressible
transport also registers a constant `nu`, which VelaCFD does not write
(with a notice when a pattern matches `nu`). Decomposed runs write the same files as v1912:
the processors' pieces one after the other (points not merged, `cellID`
the global cell index, and with `writeIds` a `procID` array), patch point
values from each processor's own faces.

## setFlow, valueAverage, writeDictionary, Curle, randomise, columnAverage, energyTransport

- `setFlow` (`mode`, `scale` (Function1 of time, default 1),
  `reverseTime`), as v1912 in every mode, including its quirks. After
  `reverseTime` U and phi are negated, then both are multiplied by
  `scale(t)`. The modes:
  - `function` (`velocity`, a vector Function1 of time): U in the cells
    `velocity(t)`, its fixedValue patches `velocity(t)` (with the reverse
    sign but not scaled), phi = U.Sf on every face.
  - `rotation` (`omega` Function1, `origin`, `refDir`, `axis`): U =
    `omega(t) (-z, 0, x)` with (x, y, z) = C - origin, then `U & R`, and
    phi = flux(U) (linear interpolation).
  - `vortex2D` (`origin`, `refDir`, `axis`): U = `(-sin(2 pi z) sin^2(pi x),
    0, sin(2 pi x) sin^2(pi z)) & R`; phi from the stream function
    `sin^2(pi x) sin^2(pi z)/pi` at the points, summed along each face's
    edges times their y extent (R is not applied to phi).
  - `vortex3D` (`origin`, `refDir`, `axis`): U = the 3-D deformation field
    `(2 sin^2(pi x) sin(2 pi y) sin(2 pi z), -sin(2 pi x) sin^2(pi y)
    sin(2 pi z), -sin(2 pi x) sin(2 pi y) sin^2(pi z)) & R`; phi = the same
    field at the face centres & Sf, with the face centre relative to
    `origin` on internal faces but absolute on boundary faces (v1912).

  R has the rows `refDir`, `axis` and `refDir ^ axis` (normalised). The
  rotation and vortex modes accept only zeroGradient and empty U patches.
  Writes U and phi. Incompressible solvers only. The function mode is
  validated with `-postProcess`; the other three with interIsoFoam's
  discInReversedVortexFlow, notchedDiscInSolidBodyRotation and
  sphereInReversedVortexFlow tutorials (U and phi identical to OpenFOAM).
- `valueAverage` (`functionObject`, `fields`, `window`, default no window,
  `resetOnRestart`): running time averages of the named results of another
  function object (`max(p)`, `min(p)`, `max(mag(U))` of fieldMinMax,
  `areaAverage(outlet,p)` of surfaceFieldValue, `volAverage(p)` of
  volFieldValue, ...) in `valueAverage.dat`; a result that does not exist
  is written `n/a`. With a window the weight of the new value is
  dt/window once the window is full, else dt over the time averaged. Vector
  results are rounded to `writePrecision` digits first, as v1912. In
  OpenFOAM v2412 cases `windowType` picks the window: `approximate` (the
  above), `none` (no window) or `exact` (the time-weighted mean of the
  values of the last `window` seconds, as v2412 keeps them); the log adds
  each mean's `delta` from the current value.
  On a restart v2412 carries on from the state in
  `uniform/functionObjects/functionObjectProperties` of the start time
  (each field's averaging time, the means and, for an exact window, the
  window's times and values, as v2412 rounds them) unless
  `resetOnRestart`; that file is written in v2412's layout.
- `writeDictionary` (`dictionaries`): logs the dictionaries it monitors;
  nothing is written.
- `Curle` (`patches`, `c0`, `result`, default `Curle`): the far-field
  Curle acoustic pressure `r.dF/dt / (4 pi c0 |r|^2)`, with F the sum of
  p Sf over the patches and r measured from their area-weighted centre,
  as v1912 (it has no near-field term). dF/dt uses the ddt scheme (Euler
  or backward) on old values of p that start when first asked for, so the
  first value is zero, and it is zero with `-postProcess` and in steady
  runs, as v1912. backward takes Euler's coefficients while the old-old
  value is a copy, as v1912. The field exists from the first execute, so a
  probes object asking for it opens its file in that time's directory
  (`probes/<first step>/Curle`), as v1912.
  In a case with an OpenFOAM v2412 banner, `Curle` is v2412's: the
  acoustic pressure `p(Curle)` = sum over the patch faces of
  `(p/|r|^2 + dp/dt/(c0 |r|)) Sf.r/|r|` / (4 pi), at `observerPositions`
  (`input point`) or at the face centres of a surface file (`input
  surface`, `surface <file>.obj|.stl`), written per time step as
  `postProcessing/<name>/<start>/observer<i>.dat` (`output point`) or as a
  collated EnSight series `postProcessing/<name>/surface/` (`output
  surface`, `surfaceType ensight`; other surface writers and uncollated
  EnSight are refused). dp/dt on the patches is `fvc::ddt(p)` on old
  values of p that start as copies when first asked for (v2412's backward
  takes deltaT0 = GREAT on the first time step only). Gate `des2412`.
- `randomise` (`field`, `magPerturbation`): `<field>Random` (v1912 ignores
  `result`), the field plus `magPerturbation` times a random unit
  direction in each cell (a sign for scalars). The random numbers are
  those of v1912 (a drand48 generator seeded 1234567 at every execution),
  so the result is identical to OpenFOAM's.
- `columnAverage` (`patches`, `fields`): `<name>:columnAverage(<field>)`,
  the arithmetic mean over each column of cells extruded from a patch face
  (found by walking to the opposite face of each cell up to the boundary).
  Cells in no column count to the first column, as v1912. Needs a mesh
  layered from the patches (else refused). The values on `zeroGradient` and
  `kqRWallFunction` patches follow the new cell values. In decomposed runs
  the columns go on across processor patches.
- `energyTransport` (`field`, default T, `Cp`, `kappa`, `rhoInf`, `Prt`,
  `phases ()`): solves `rhoCp (ddt(T) + div(phi, T)) - laplacian(kappa +
  rhoCp nut/Prt, T) = 0` with `rhoCp = rhoInf Cp`, like scalarTransport.
  Single phase, incompressible, transient runs without relaxation of T;
  steady or relaxed runs are refused (v1912's relaxed solve differs from
  this form in a way not reproduced yet), as are `phases` lists and
  fvOptions there.
  With a `phaseThermos` dictionary (multiphaseInterFoam's mixerVessel2D
  tutorial) it is the v1912 multiphase form: `Cp` and `kappa` are the
  phase-fraction weighted sums over the listed phases, `rhoCp = rho Cp` with
  `rho` the solver's density field, `phi` names the mass flux (`rhoPhi`), and
  `ddt(rhoCp, T) + div(interpolate(Cp) phi, T) - Sp(ddt(rhoCp) +
  div(rhoCpPhi), T) - laplacian(kappa + Cp nut rho/Prt, T)` is solved with
  `rhoCp`'s old time from the previous step, relaxed when the equation has a
  relaxation factor. Its `fvOptions` may hold one `viscousDissipation`
  source for the field (`rho` a field name; `rhoInf` stops v1912 with a
  dimension error and is an error here too); fv::option reads `active`, not
  `enabled`. Euler time stepping only; compressible-form turbulence models
  (driftFluxFoam, compressibleInterFoam) are refused, as v1912 stops there.
  Validated in `tests/multiphase/inter_mrf_openfoam_validation.sh`
  (T - 300 to 2e-11 with strong viscous heating).

## energySpectrum

`U` (default the solver's velocity) on a uniform N x N x N box mesh of
cubic cells with N a power of two (refused otherwise: v1912 drops the
function object on other meshes and its FFT is wrong for other N), written
at each write time to `postProcessing/<name>/<time>/<name>.dat` with the
columns `kappa E(kappa)`, kappa = b 2 pi / L for bins b = 0 .. N-1. The
3D FFT of each velocity component is normalised by N^3 and a mode adds
half its energy to its bin, the sum divided by 2 pi / L (modes beyond the
last bin are dropped). The binning is v1912's: the cells are gathered in
I-J-K order from their centres (cellAddr = k + j N + i N^2), the FFT
output is shifted so that slot m of each axis holds index (m + N/2) mod N,
and slot a goes to bin round(|(i, j, k)|) with i = round((C - c0 -
deltaC/2)/deltaC (N - 1)) of its cell centre, where c0 and deltaC are the
minimum and the extent of the cell centres. These are evaluated in v1912's
floating-point order, so the half-integer ties round as they do there for
any box size (cubes of 0.125 and 0.1 match to 1e-12). Refused in decomposed runs.

## ensightWrite

`ensightWrite` (`fields`, `format` ascii or binary, default the controlDict
`writeFormat`, `patches`, `noPatches`, `width`, default 8) writes EnSight
Gold files as OpenFOAM v1912: `postProcessing/<name>/<case>.case` and
`data/<time index>/` with `geometry` (at the first write only: the mesh does
not move), one file per field (cell and patch-face values) and `time`.
Parts are the cells (`internalMesh`) and every selected non-empty patch.
Hexahedra, prisms (`penta6`), pyramids and tetrahedra are written as such
and every other cell as `nfaced`, patch faces as `tria3`, `quad4` and
`nsided`; values are rounded to single precision (`%12.5e` in ascii).
Output is identical to v1912's on hexahedral, prismatic and polyhedral
meshes (pyramids and tetrahedra not checked). `fields` may hold regular
expressions, as for vtkWrite. `nodeValues true` writes point values
instead (the cell-to-point interpolation of cellPoint sampling, matching
v1912's volPointInterpolation): each part holds one `coordinates` block,
the internal part at every mesh point and each patch at its points, and the
case file declares the variables `per node` (serial runs only). Cell
zones (`selection`), face zones and `collateTimes false` are refused. `consecutive true` numbers the
time directories 0, 1, 2, ... in write order instead of by time index, and `overwrite true` removes an
existing output directory at the first write, as v1912's ensightCase. Decomposed runs write the merged mesh as v1912: the
points of processor 0, then each next processor's new ones, and each
element type in rank order.

## regionSizeDistribution

`regionSizeDistribution` (`field`, `threshold`, `patches`, `maxDiameter`,
optional `minDiameter` (0), `nBins`, `fields`, `setFormat raw`) follows
OpenFOAM v1912. The cells are split into regions: a face separates two
cells only when one is above `threshold` and the other below (a cell at the
threshold joins both sides). Regions touching `patches` are the liquid
core; other regions with a mesh volume above `maxDiameter^3/6` (v1912's
largest droplet volume, without the factor pi) are background; of the
rest, those whose volume of `field` exceeds `threshold` times their mesh
volume are droplets, of diameter `(6 V/pi)^(1/3)` from that field volume.
`<field>_liquidCore` and `<field>_background` are the field in those
regions and zero elsewhere (patch values are the field's). When there are
droplets, `postProcessing/<name>/<time>/diameter_<q>.xy` holds per bin the
count and the `_sum`, `_avg` and `_dev` (standard deviation) of the droplet
volume and of the field-volume-weighted droplet averages of `fields`
(scalars, and `x`, `y`, `z` and `mag` of vectors; names that are not fields
are skipped). A droplet goes in bin `(d - minDiameter)/delta`, truncated
towards zero, and the bins are written at `(i + 1/2) delta` without
`minDiameter`, as v1912 does; a droplet outside the bins is an error (v1912
aborts). The field is looked up, else read from the time directory.
Output files and fields are identical to v1912's, also in decomposed runs
(regions joined across processor patches). `isoPlanes`, field name
patterns and cyclic patches are refused.

## stabilityBlendingFactor

`stabilityBlendingFactor` (`field`, the switches `switchNonOrtho`,
`switchGradCc`, `switchFaceWeight`, `switchSkewness`, `switchResiduals` and
`switchCo` (all required), their `min...`/`max...` limits with v1912's
defaults, `tolerance` 0.001, `writeToFile`) follows OpenFOAM v1912. Each
criterion gives a cell indicator from 0 to 1, linear between its limits:
`nonOrthoAngle` and `skewness` (checkMesh `-writeFields` fields: loaded
with `readFields`, else read from `constant/` as `checkMesh -constant`
writes them; missing is an error) are 1 at `min...` and above,
`faceWeight` is 1 at `minFaceWeight` and below, and the cell-centre
gradient (the sum over x, y and z of the magnitude of the Gauss gradient of
the cell-centre component, zeroGradient on the patches) is 1 at
`minGradCc` and above. As in v1912 the indicator is kept from one
execution to the next and raised to each criterion.

`switchResiduals` (`residual`, default `initialResidual:p`; `P`, `I`, `D`,
`maxResidual`) reads the residual field of a `solverInfo` object with
`writeResidualFields true` (see solverInfo). Once that field exists (after
the first iteration; before, v1912's warning is printed), the indicator is
first set to a PID response: per cell e = |mean|r| - |r||, its trapezoidal
integral and its change, f = P e + I int(e) + D de, indicator =
clamp(|f - mean|r||/(maxResidual mean|r|), 0, 1), mean|r| including v1912's
1e-300. It needs the residual fields, which only the SIMPLE incompressible
solvers make; elsewhere it is refused.

The face field `result` (default `stabilityBlendingFactor(<field>)`) is
the linear interpolate of the indicator, made when the object is created
and updated at each execution: the `localBlended` schemes read it (see
numerics). Each step `stabilityBlendingFactor.dat` gets the number of cells
within `tolerance` of 1 (scheme 1), of 0 (scheme 2) and in between, and
`blendedIndicator<field>` is written with the solver fields at write times
(not with `-postProcess`, as in v1912). Counts and fields are identical to
v1912's. `switchCo` is refused. Decomposed runs count over all processors.

## writeObjects

Writes the listed `objects` at write times. A field already in the time
directory (written by the solver or by an earlier function object) is left
as it is; a field the run holds but does not write, such as `nuEff`, is
written; anything else is reported as ignored.

## Mole fractions and specie reaction rates

These run in the multi-species solvers (reactingFoam, rhoReactingFoam,
rhoReactingBuoyantFoam). The `psi` forms need an hePsiThermo mixture and
the `rho` forms an heRhoThermo one; the other combination stops the run,
as OpenFOAM's "Cannot find thermodynamics model" does.

- `psi/rhoReactionThermoMoleFractions` writes `X_<specie> = W Y_k / W_k`
  for every specie (W: the local mixture's molecular weight, on cells and
  boundary faces; `calculated` patches, dimensionless). As in OpenFOAM
  v1912, the fractions are computed when the object is created and each
  time it executes, and they are written with the solver's fields, so a
  time directory holds the fractions of the previous time step (OpenFOAM
  runs function objects at the start of the next step).
- `psi/rhoSpecieReactionRates` writes, for every reaction r (one row each)
  and every specie k (one column each, in the mixture's order), the volume
  average of `omega_r W_k` over `regionType all` (default) or a `cellZone`
  (`name`): omega_r is the net molar rate of the reaction at the current
  state (c = rho Y/W, no Treact test). As in v1912 (`calculateRR`), the
  value is omega_r times the molecular weight of each specie whether or
  not the specie takes part in the reaction. The header lists the region,
  cells, volume, nSpecie and nReaction; each write ends with two blank
  lines. It needs the chemistry switched on (Vela has no chemistry model
  otherwise).
- `psiReactionsSensitivityAnalysis` runs in chemFoam (the only function
  object chemFoam runs; v1912 refuses it on meshes of more than one cell).
  At each step, for every reaction and specie, RR = omega_r W_k of the cell
  goes to the production table if positive, to the consumption table if
  negative (the other keeps its last value, as in v1912), and both are
  zeroed if it is 0; dt RR adds to productionInt or consumptionInt, which
  each write prints and resets ("start time : ... end time :...", the end
  time summing the steps). `executeControl` must be every time step and
  `writeControl` `timeStep` or `writeTime`. `rhoReactionsSensitivityAnalysis`
  stops the run, as in v1912 (chemFoam's chemistry is psiReactionThermo's).
- `XiReactionRate` (XiFoam) writes `St = Xi Su` and `wdot = St |grad b|`
  (scheme `grad(b)`) at each write.

`tests/combustion/reacting_validation.sh` compares both with OpenFOAM
v1912 on counterFlowFlame2D with the chemistry on, to 0.1 s: the `X_`
fields as reactingFoam (psi) and as rhoReactingFoam and
rhoReactingBuoyantFoam (rho) agree to 1e-9, the reaction-rate tables (all
cells and a cellZone) to 4e-9, and the tables of the GRI-Mech 3.0 cases
(325 reactions, seulex and Rosenbrock34) to 3.5e-10. Rates below 1e-12 of
the largest in a table are compared at that scale: they come from radicals
whose concentrations are under the chemistry solvers' tolerances.
`tests/combustion/chem_validation.sh` runs the gri tutorial's
psiReactionsSensitivityAnalysis (at write times and every 50 steps, up to
59 ms): the four tables agree to 1.5e-7. After ignition, near equilibrium,
a net rate is a small difference of large forward and reverse rates, and
the 1e-12 differences of the state become about 1e-3 in the rates, so the
gate stops before it. `tests/combustion/xi_validation.sh` compares St and
wdot of XiReactionRate on moriyoshiHomogeneous to 2e-12.

## extractEulerianParticles

Turns the parts of a phase that cross a faceZone into particles, written as
the cloud `lagrangian/eulerianParticleCloud` (OpenFOAM's injectedParticle
format: `positions`, `tag`, `soi`, `d`, `U`, `origId`, `origProcId`, and
`uniform/lagrangian/eulerianParticleCloud/cloudProperties`). Entries:
`faceZone`, `alpha`, `alphaThreshold` (0.1), `U`, `rho`, `phi`,
`nLocations` (0), `minDiameter`, `maxDiameter`. At every step the zone faces
where the interpolated phase fraction exceeds the threshold are split into
connected regions (through shared edges). Each region gathers |phi| dt,
and the volume-weighted face centre and velocity. A region with no
successor at the next step becomes a particle with diameter cbrt(6V/pi),
the current time as `soi`, and as `tag` the coarse face of its first face
(the zone agglomerated into `nLocations` faces, as pairPatchAgglomeration
does) or -1. The counters (collected and discarded particles and volume)
go to `uniform/functionObjects/functionObjectProperties` and are read
back on restart.

As in v1912: patch-face values are read only when the patch is not the
first patch of the mesh (patch 0 contributes zero), several objects write
into the same cloud directory (when the later one has no particles, its
empty `tag`, `soi`, `d` and `U` replace the earlier one's), and `origId`
and `particleCount` count the particles of all objects. Decomposed runs
and two-dimensional meshes are refused, and so is a restart from a time that
holds a cloud. The fallingDrops case of
`tests/multiphase/openfoam_validation.sh` (drops and a cube falling
through an internal zone and out of the bottom patch) compares every cloud
file at three times; they agree to about 1e-12.

## Lagrangian clouds

`icoUncoupledKinematicCloud` (`kinematicCloud`, default kinematicCloud)
tracks a kinematic cloud (constant/<cloud>Properties) through the flow of
an incompressible solver such as pimpleFoam, without affecting it: rho from
transportProperties (`rho`), mu = rho nu, g from constant/g (zero without
it), U (and its cellPoint values) of the current step. It evolves at every
execute and writes `lagrangian/<cloud>` with the solver's fields, as v1912.

The objects below read the clouds of the particle solvers
(icoUncoupledKinematicParcelFoam, DPMFoam, MPPICFoam, reactingParcelFoam,
sprayFoam) and of icoUncoupledKinematicCloud:

- `cloudInfo` (`clouds`, required) writes at each write the parcel count,
  the mass in the system, the largest diameter, D10 and D32 to
  `postProcessing/<name>/<start>/<cloud>.dat`. Like v1912, D10 and D32 are
  sum(n d^i) / sum(n d^j) (no root). With a `selection` (OpenFOAM v2412,
  the same actions as dataCloud's) the totals are of the chosen parcels:
  mass pi/6 sum(n rho d^3), and zeros when none is chosen. Not in
  decomposed runs.
- `dataCloud` (`cloud` or `clouds`, `field`, `precision`, `width`,
  `directory`, `selection`) writes `# x y z <field>` and one line per
  parcel to `postProcessing/<name>/<cloud>_<timeIndex>.dat`; nothing when
  no parcel is selected.
- `vtkCloud` (`cloud` or `clouds`, `fields`, `format`, `precision`, `width`,
  `cellData`, `prune`, `directory`, `selection`) writes the parcels and
  their fields (label fields, then scalars, then vectors, each sorted by
  name; positions as Float32 points) to
  `postProcessing/<name>/<cloud>_<timeIndex>.vtp`, keeps
  `<cloud>.vtp.series`, and records the file and fields in
  `uniform/functionObjects/functionObjectProperties`.
- `particleDistribution` (`cloud`, `nameVsBinWidth ((field width) ...)`,
  `setFormat` raw or csv) writes, per scalar field or vector component, the
  histogram of the parcel values normalised as distributionModels::general
  does (by the trapezoidal area of the bin counts plus 1e-150, so a single
  bin gives count/1e-150) to `postProcessing/<name>/<time>/<f>_<f>.xy` or
  `.csv`. As in v1912, `tagField` groups nothing, label fields are not
  binned, and identical values on a bin boundary give an empty table. A
  maximum value that is an exact multiple of the bin width (v1912 writes
  past its bin table there) stops the run.

The parcel fields are those v1912's writeObjects gives: `origProc`,
`origId`, `active`, `typeId`, `nParticle`, `d`, `dTarget`, `U`, `rho`,
`age`, `tTurb`, `UTurb`; `f`, `angularMomentum`, `torque` (colliding
clouds); `UCorrect` (MPPIC); `T`, `Cp` (thermo and reacting); `mass0` and
`Y<specie><state>` for single-phase reacting clouds with parcels;
reacting multiphase clouds give each component's fraction times its phase
fraction and no `mass0`; spray clouds add their parcel fields.

`selection` holds v1912's parcel selection actions in order: `all`,
`clear`, `invert`, `ignore`, and `add`, `subtract`, `subset`, `use` with
`source stride` (`stride`: origId divisible by it; as in v1912 a stride of
1 only acts with add and subtract) or `source field` (`field`, `accept
(op value)` or `(op value) and|or (op value)` with lt, le, gt, ge, eq, neq
or their long names; vector fields test their magnitude). Decomposed runs
are refused for dataCloud and vtkCloud.

`tests/lagrangian/kinematic_validation.sh` runs cloudInfo, dataCloud,
vtkCloud (stride and field selections, ascii and binary, cellData) and
particleDistribution on the hopper rebound case, and
icoUncoupledKinematicCloud in pimpleFoam on a lid-driven cavity (parcels
~1e-14); `tests/lagrangian/reacting_validation.sh` runs the first three on
the parcelInBox droplet. The files and the functionObjectProperties
entries are identical to v1912's.

## dsmcFields

For dsmcFoam. At write times it reads the fieldAverage means `rhoNMean`,
`rhoMMean`, `momentumMean`, `linearKEMean`, `internalEMean`, `iDofMean`
and `fDMean` (so fieldAverage of those fields must come before it) and
writes, with k the Boltzmann constant:

- `UMean` = momentumMean / rhoMMean;
- `translationalT` = 2/(3 k rhoNMean) (linearKEMean - 0.5 rhoMMean |UMean|^2);
- `internalT` = (2/k) internalEMean/iDofMean;
- `overallT` = 2/(k (3 rhoNMean + iDofMean)) (linearKEMean - 0.5 rhoMMean
  |UMean|^2 + internalEMean);
- `p` = k rhoNMean translationalT, and on wall patches the normal
  component of `fDMean`.

Boundary values follow from the boundary values of the means. As in v1912,
nothing is written while `rhoNMean` is <= 1e-300 in some cell or boundary
face (a cell no molecule has visited yet). dsmcFoam's cloud fields (`rhoN`,
`momentum`, `fD`, ...) are fields of the run for every function object.
`tests/lagrangian/dsmc_validation.sh` runs the dsmcFoam tutorials with
their function objects (fieldAverage, dsmcFields and, on wedge15Ma5,
forces with directForceDensity): fields identical to v1912's, force tables
within 5e-16.

## hydrostaticPressure

`libinitialisationFunctionObjects`' hydrostatic initialisation, for the
buoyant p_rgh solvers (buoyantPimpleFoam, buoyantSimpleFoam). At
construction it reads `ph_rgh` (entry `ph_rgh`) from the start time and,
when the run starts at time index 0 (no `uniform/time`, or index 0 there)
or with `reInitialise true`:

- incompressible equations of state (rhoConst, incompressiblePerfectGas,
  icoPolynomial): the thermo is corrected, rho taken from it,
  p = ph_rgh + rho gh + pRef and p_rgh = ph_rgh;
- otherwise p = ph_rgh + rho gh + pRef, thermo and rho are corrected, and
  `nCorrectors` (5) times the hydrostatic balance
  laplacian(rhof, ph_rgh) == div(phig), phig = -rhof ghf snGrad(rho) |Sf|,
  is solved (fixedFluxPressure constrained, `relaxationFactors` of
  ph_rgh applied), each followed by p, thermo and rho; then
  p_rgh = ph_rgh and ph_rgh is written.

Then rho, p_rgh and p are written into the start time. ph_rgh is written
again at every write time. `pRef` is `none` (0) or `pInf` with
`pRefValue`; v1912's buoyant solvers register no `pRef` field, so the
default `pRef` is refused (OpenFOAM stops there). The solver's initial mass
and flux are those from before the initialisation, as in v1912.
`tests/functionObjects/hydrostatic_validation.sh` compares hotRoom with a
hot box (compressible, pInf with a restart, incompressiblePerfectGas):
initial and final fields within 1e-9 of v1912's.

## electricPotential, graphFunctionObject and runTimePostProcessing (OpenFOAM v2412)

- `electricPotential` (`phases` with `sigma` and, with
  `writeDerivedFields`, `epsilonr` per phase fraction, or single `sigma`
  and `epsilonr`; `V`, `E`, `nCorr`, `tolerance`, `writeDerivedFields`,
  `electricField`): solves -laplacian(sigma, V) = 0 for
  `electricPotential:V` with the phase-fraction-weighted conductivity,
  relaxed with the `electricPotential:V` equation factor of fvSolution.
  `writeDerivedFields` writes the current density
  `electricPotential:J` = -sigma grad(V) and the charge density
  `electricPotential:rho` = div(eps0 epsilonr (-grad(V))); `electricField`
  writes `electricPotential:E` = -grad(V). Its fields are written after it
  runs at write times, as v2412. fvOptions in the function object are
  refused.
- The `electrostaticDeposition` wall condition of `electricPotential:V`
  (`h`, `CoulombicEfficiency`, `resistivity`, `phases` with `sigma`,
  optional `jMin`, `qMin`, `Rbody`, `Vi`, `Vanode`, `qCumulative`,
  `Vfilm`; uniform or nonuniform values) grows the coating thickness h
  from the current density once per time step and raises the wall
  potential with the film and body resistance, capped at `Vanode`. It
  writes its state as v2412 (constant coefficients as `constant`, defaults
  left out) and the field `electrostaticDeposition:h`.
- `graphFunctionObject` (`functions` with `object`, `entry`, `title`,
  `colour`, `dashes`; `xMin`, `xMax`, `yMin`, `yMax`, `xlabel`, `ylabel`,
  `width`, `height`, `strokeWidth`, `logScaleX`, `logScaleY`, `drawGrid`,
  `writePrecision`): plots results of other function objects (solverInfo
  `<field>_initial`, `_final`, `_iters`; forceCoeffs, surfaceFieldValue
  and volFieldValue results) against time, written as
  `postProcessing/<name>/<time>/<name>.svg` at its write times, byte for
  byte as v2412. Where v2412 stops with a floating-point exception (an axis
  range that is empty or reversed, such as `logScaleX` with times below 1
  and no `xMin`), VelaCFD stops with an error.
- `runTimePostProcessing` is **not supported**: the case runs, but VelaCFD
  does not render these images, and says so in the log. ParaView can make
  them from the written results.

## Running function objects on existing results (-postProcess)

`vela -postProcess` (or `velaSimple -postProcess`, ...) runs the
controlDict function objects on the time directories of a case without
solving, like OpenFOAM's `<solver> -postProcess`. Times are chosen with
`-time` (comma-separated values and ranges `a:b`, `:b`, `a:`),
`-latestTime` and `-noZero`; by default all times. Each time is a write
time: `p`, `U`, `phi` (or the flux of U) and the turbulence fields are read
from it, and the function objects run once. Tables keep one file across
the times, as in OpenFOAM: under the controlDict start time, except probes,
which start at the first processed time. Validated against
`simpleFoam -postProcess` on pitzDaily.

`-func <call>` (repeatable) and `-funcs '(<call> <call> ...)'` run the
named function objects instead of controlDict's, as OpenFOAM's
`-postProcess -func` does. A call is `name(arguments)`: positional arguments
are fields, `key=value` arguments are entries of the function object (for
example `rhoInf=1`), and results go to `postProcessing/<call without
spaces>/`. Function object types are called by their name (`mag(U)`,
`grad(p)`, `add(p,k)`, `vorticity`, `Q`, `CourantNo`, `yPlus`, ...), plus
these shorthands, matched to OpenFOAM v1912's results:

| Call | Runs |
|---|---|
| `flowRatePatch(name=<patch>)`, `flowRateFaceZone(name=<zone>)` | surfaceFieldValue `sum(phi)` |
| `patchAverage(name=<patch>, <fields>)`, `patchIntegrate(...)` | surfaceFieldValue `areaAverage` / `areaIntegrate` |
| `cellMin(<fields>)`, `cellMax(<fields>)` | volFieldValue `min` / `max` (default fields `U p`) |
| `minMaxMagnitude(<fields>)`, `minMaxComponents(<fields>)` | fieldMinMax (default fields `U p`) |
| `staticPressure`, `totalPressureIncompressible` | pressure `static(p)` / `total(p)`, `rhoInf 1.2` unless given |
| `totalPressureCompressible` | pressure `total(p)` with `rho rho` |
| `R` | turbulenceFields `R` |

`#includeFunc` in controlDict (OpenFOAM Foundation dialect; OpenFOAM v1912
does not read it) is still ignored with a warning.

## Validation

`tests/functionObjects/openfoam_validation.sh` runs pitzDaily (simpleFoam,
k-epsilon, from a non-uniform start) and the lid-driven cavity (pimpleFoam,
PISO) in OpenFOAM v1912 and VelaCFD with tight linear-solver tolerances
and compares every output:

| Case | Output | Largest relative difference |
|---|---|---|
| pitzDaily | force.dat, moment.dat, coefficient.dat | 1.4e-10 |
| pitzDaily | yPlus.dat and the yPlus field | 1.1e-10 |
| pitzDaily | wallShearStress field | 2.1e-11 |
| cavity (Euler, backward) | ddt, ddt2 (magSqr, mag), zeroGradient, surfaceInterpolate, flux, patchProbes, fieldExtents, histogram, fieldValueDelta | 7.7e-11 |
| pitzDaily (-postProcess, phi = interpolate(U) & Sf) | continuityError | identical |
| pitzDaily (5 cases, one restarted) | runTimeControl: same stop time, fields | 6e-11 |
| compressible cavity (laminar h and e, kOmegaSST) | MachNo, wallHeatFlux, yPlus, wallShearStress (fields and tables, -postProcess on OpenFOAM's times) | 1.3e-08 |
| compressible cavity (laminar h and e, kOmegaSST) | CourantNo, PecletNo, static(p), total(p) (-funcs) | 1.4e-13 |
| compressible cavity, laminar and kOmegaSST (heated walls, nutUSpaldingWallFunction, alphatJayatillekeWallFunction) | forces, forceCoeffs (rho field, pRef), scalarTransport (mass flux, alphaD/alphaDt), yPlus, alphat on the walls | 1.0e-07 |
| pitzDaily | scalarTransport field (limitedLinear) | 9.7e-10 |
| pitzDaily | solverInfo initial residuals | 3.3e-10 |
| cavity | force.dat, moment.dat, coefficient.dat | 1.6e-10 |
| cavity | scalarTransport field (Euler) | 3.1e-12 |
| cavity | solverInfo initial residuals | 9e-4 (first step Uy, round-off noise in both codes; later steps about 1e-6) |
| pitzDaily | fieldMinMax (magnitude, component, with and without locations) | 3.3e-11 |
| pitzDaily | probes (p, U, k, with a point outside the mesh) | 4.5e-11 |
| pitzDaily | surfaceFieldValue (sum, areaAverage, weightedAverage with scaleFactor, CoV, areaNormalIntegrate, max) | 6.4e-11 |
| pitzDaily | vorticity, Q | 1.6e-11 |
| pitzDaily | volFieldValue on a cellZone, surfaceFieldValue on a faceZone (with and without flipped faces) and on cuttingPlane sampled surfaces; serial and decomposed | 2.6e-11 |
| cavity | probes | 9.6e-12 |
| cavity | surfaceFieldValue areaIntegrate | 1.3e-11 |
| cavity | fieldAverage UMean, pMean, UPrime2Mean, pPrime2Mean (time and iteration base) | 2.4e-12 |
| pitzDaily | sets (uniform, face, midPoint, midPointAndFace, cloud, cellCentre; lines starting inside and outside the mesh, a line ending on a face) | 1.2e-10 |
| pitzDaily | surfaces (patch, one and two patches, p U nut) | 1.7e-09 |
| pitzDaily | surfaces: plane (axis-aligned and slanted, triangulate false) | 7.9e-11 |
| pitzDaily | surfaces and sets in vtk format (binary and ascii; patch, cuttingPlane, plane; cell and point data) | 1.9e-08 (single precision) |
| pitzDaily | streamLine: the tutorial's streamlines (vtk), backward with lifeTime and a seed outside the mesh, trackLength (raw) | 6.9e-08 |
| 3D cavity (-postProcess) | wallBoundedStreamLine of nearWallFields' UNear: forward raw with all walls, backward vtk with the lid a plain patch | 2e-13 (tracks identical) |
| 16^3 box (L = 0.125 and 0.1) | energySpectrum at two write times of a pimpleFoam run | 1e-12 |
| pitzDaily | cellPoint: sets (uniform, face, midPointAndFace, cloud), probes, interpolated patch surfaces | 5.4e-09 |
| pitzDaily (-postProcess) | fluxSummary (faceZone with flipped faces, directions, tolerance, scaleFactor) | identical |
| injectorPipe tutorial (-postProcess of v1912's fields after 4 iterations) | sampledTriSurfaceMesh planes (one on snapped mesh faces), fluxSummary functionObjectSurface of rhoU, fieldAverage subRegion means, surfaceFieldValue weightedAreaIntegrate on the surfaces | identical |
| pitzDaily (-postProcess) | surfaceDistance (box and spheres, two objects), blendingFactor, nearWallFields, streamFunction | 1e-12 |
| pitzDaily (-postProcess) | vtkWrite (ascii with point data and ids, binary, patch selection; connectivity, points and values) | identical |
| squareBend (rhoSimpleFoam, k-epsilon, coarsened) | the tutorial's own function objects: derivedFields, surfaces (dictionary form, surfaceFormat none, stored planes with bounds, one along cell faces), surfaceFieldValue on them (areaNormalIntegrate, uniformity, weighted operations with T and rhoU), isentropic pressure | 1.3e-11 |

Two quirks of the Ubuntu 24.04 OpenFOAM v1912 package show up in this
comparison:

- It aborts as soon as a case has function objects (`dictionary::digest()`
  fails on its SHA1 stream). The script preloads a tiny library that
  returns a fixed digest, which is only used to detect edited function
  object dictionaries.
- Its `wallShearStress` returns a wrong y component on every second face of
  a patch: those values are not smooth along the wall, and they disagree
  with the viscous force of its own `forces` function object, while
  VelaCFD's agree with it. The script compares those faces in x and z only.
