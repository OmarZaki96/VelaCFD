# Multi-region heat transfer: chtMultiRegionSimpleFoam and chtMultiRegionFoam

`vela` runs `chtMultiRegionSimpleFoam` (steady) and `chtMultiRegionFoam`
(transient) cases with `velaChtMultiRegionSimple` and `velaChtMultiRegion`.
Fluid regions run the compressible buoyant solver of `buoyantSimpleFoam`
and `buoyantPimpleFoam` ([heat-transfer.md](heat-transfer.md)); solid
regions solve the solid energy equation; the regions are coupled through
their shared walls.

```bash
vela -case path/to/case                     # application chtMultiRegionFoam
velaChtMultiRegionSimple -case path/to/case # direct entry point, same options
```

## Case layout

As OpenFOAM's multi-region cases (for example the `multiRegionHeater`
tutorial after `splitMeshRegions -cellZones`):

| File | Content |
|---|---|
| `constant/regionProperties` | `regions ( fluid (bottomWater topAir) solid (heater leftSolid ...) );` |
| `constant/<region>/polyMesh` | the region's mesh |
| `constant/<region>/thermophysicalProperties` | `heSolidThermo` (solids), `heRhoThermo` (fluids) |
| `constant/<region>/turbulenceProperties`, `radiationProperties` | fluids: the turbulence model and radiation (`P1`, `fvDOM` or `viewFactor`, see [heat-transfer.md](heat-transfer.md#radiation)); solids: `none` or `opaqueSolid` (its `constantAbsorptionEmission` emissivity is used by the fluid walls' `solidAbsorption`) |
| `constant/g`, `constant/hRef` | gravity and the reference height, shared by all fluid regions |
| `<time>/<region>/T`, `p`; fluids also `U`, `p_rgh` and the turbulence fields | the region's fields (written back the same way, fluids with `phi`) |
| `system/<region>/fvSchemes`, `fvSolution` | the region's schemes, solvers (`h`, `hFinal`, fluids `rho`, `U`, `p_rgh`, ...), `SIMPLE`/`PIMPLE` and relaxation |
| `constant/<region>/fvOptions` or `system/<region>/fvOptions` | the region's finite-volume options (optional) |
| `system/controlDict`, `system/fvSolution` | time control (`maxCo`, `maxDi`); `PIMPLE/nOuterCorrectors` (transient) |

Solid thermophysical model: `heSolidThermo` with `pureMixture`,
`constIso` (`kappa`) or `constAnIso`, `hConst` (`Cp`, `Hf`), `rhoConst`
(`rho`) and `sensibleEnthalpy`.

An anisotropic solid (`transport constAnIso`) gives `kappa (k1 k2 k3)`
along the axes of a `coordinateSystem` in its thermophysicalProperties:

```
coordinateSystem
{
    type        cartesian;
    origin      (0 0 0);
    rotation    { type axes; e1 (0.866 0.5 0); e3 (0 0 1); }  // or coordinateRotation { type axesRotation; ... }
}
```

Its energy equation diffuses with the tensor `R diag(k) R^T / Cp`
(`laplacian(alpha,h)`, the tangential part explicit), while, as in v1912,
the coupled boundary condition and the diffusion number for `maxDi` use
the scalar `|kappa|`. Two orthogonal axes (any two of `e1`, `e2`, `e3`) or
`type none` are supported; other coordinate systems and rotation types
are refused by name.

## Algorithm

Each iteration (steady) or outer corrector (transient) solves the fluid
regions, in the order of the `fluid` list, then the solid regions, as
OpenFOAM v1912.

A fluid region takes one step of the buoyant solver on its own mesh:

- steady: one `buoyantSimpleFoam` iteration (momentum, energy, pressure,
  turbulence), with its relaxation;
- transient: on the first outer corrector the density equation; then
  momentum (if `momentumPredictor`), the species of a multi-component
  mixture (below), energy and the `nCorrectors` pressure
  correctors; turbulence on every outer corrector (v1912's
  `chtMultiRegionFoam` ignores `turbOnFinalIterOnly`); the density from the thermophysical model after
  the final one. As `chtMultiRegionFoam`, which has no `createDpdt`, the old
  pressure level for `dpdt` is taken at the first pressure corrector, so
  `dpdt` is zero in the first energy equation.

A solid region:

- steady: `-laplacian(betav*alpha, h) = fvOptions(rho, h)`;
- transient: `ddt(betav*rho, h) - laplacian(betav*alpha, h) = fvOptions(rho, h)`
  (Euler, or `steadyState`: the solid then has no ddt term, as the
  reverseBurner tutorial's), with the `hFinal` solver on the final outer
  corrector;
- the equation is relaxed with `relaxationFactors/equations/h` (`hFinal`
  on the final outer corrector, unrelaxed when absent), constrained by the
  options, solved, and the options correct `h`;
- `nNonOrthogonalCorrectors` from the region's `SIMPLE`/`PIMPLE` dictionary;
- then `T` from `h` and the `Min/max T` line.

`alpha = kappa/Cp`; `betav` is the region's `betavSolid` field when the
start time has one (a solid volume fraction), else 1. With `adjustTimeStep yes`, the time step follows the
largest fluid Courant number (`maxCo`, default 1) and the largest solid
diffusion number (`maxDi`, default 10; `maxDeltaT`), the latter being
`deltaCoeffs^2 kappa/(rho Cp) deltaT` over a region's faces, including its
boundary faces. The first step is `min(maxCo/Co, maxDi/Di) deltaT`; later
steps take the smaller of the fluid factor `min(maxCo/Co, 1 + 0.1 maxCo/Co,
1.2)` and the solid factor `min(maxDi/Di, 1.2)`. Each region's Courant or
diffusion number is logged.

## Coupling between regions

Regions meet at `mappedWall` patches (`sampleMode nearestPatchFace`,
`sampleRegion`, `samplePatch`, as `splitMeshRegions` writes them). Each
face is matched once to the nearest face centre of the sample patch. The
temperature condition
`compressible::turbulentTemperatureCoupledBaffleMixed` (`Tnbr T`,
`kappaMethod solidThermo` in a solid, `fluidThermo` in a fluid) is a mixed
condition updated whenever the region's energy equation is assembled:

- reference value: the temperature of the neighbour region's cell behind the
  matched face;
- reference gradient: 0, or with
  `compressible::turbulentTemperatureRadCoupledMixed` (`qr`, `qrNbr`: the
  radiative heat flux field of this side and of the neighbour, `qr` or
  `none`) `(qr + qrNbr)/kappa`, with the fluid regions' radiation `qr`
  (viewFactor, P1 or fvDOM);
- value fraction: `nbrKDelta/(nbrKDelta + KDelta)`, `KDelta = kappa *
  deltaCoeffs` on each side, with `kappa` the solid's conductivity or, in a
  fluid, `kappa + Cp alphat` (the turbulent conductivity at the wall);
- contact resistance: `thicknessLayers` and `kappaLayers` on a patch put
  layers between its region and the neighbour: the neighbour's `KDelta`
  becomes the layers' conductance `1/sum(thickness/kappa)` and the
  reference value the neighbour's wall temperature (as v1912);
- `thermalInertia true` (`turbulentTemperatureRadCoupledMixed`, transient
  runs): the wall layers' heat capacity on both sides, `mCpDt = rho Cp /
  deltaCoeffs / deltaT`, pulls the wall towards its temperature of the
  previous time step: value fraction `alpha/(alpha + KDelta)` and reference
  value `(nbrKDelta Tnbr + (mCpDt + mCpDtNbr) Told)/alpha`, with `alpha =
  nbrKDelta + mCpDt + mCpDtNbr`.

Outer walls can take `externalWallHeatFluxTemperature` (`kappaMethod` of
the region, `qr` or `none`): `mode power` (`Q` in W over the patch), `flux`
(`q`, W/m2) or `coefficient` (`h`, `Ta` a constant or a Function1 of time,
optional `thicknessLayers`/`kappaLayers` and `emissivity` for radiation to
the ambient), with `relaxation` and `qrRelaxation`, as v1912 (including its
quirk that the wall temperature is recomputed from the enthalpy after each
solve).

Between a fluid and a solid, `humidityTemperatureCoupledMixed` (the
windshieldCondensation tutorial) adds a water film on the wall: `mode`
`inert`, `condensation`, `vaporization` or `condensationAndEvaporation`,
`specie` (the fluid's vapour mass fraction, for example `H2O` carried by a
`scalarTransport` function object with `region <fluid>`),
`carrierMolWeight`, `L`, `Tvap`, the `liquid` properties (`defaultCoeffs
yes` or NSRDS coefficients) and an initial `thickness`. As v1912, the film
condenses below the dew point (Magnus formula) with a condensation heat
transfer coefficient, evaporates above `Tvap` by a Sherwood correlation,
adds its latent heat and heat capacity to the wall's balance on both sides,
sets the vapour's wall gradient, and its thickness is written as
`<specie>Thickness` in the fluid region. `constantMass` and renamed
`p`/`U`/`rho`/`mu`/`qr` fields are refused; on restart the film starts from
`thickness` again (v1912 does not read the mass back either).

The enthalpy takes the corresponding `mixedEnergy` condition. Regions solved
later in an iteration see the temperatures the earlier ones just computed.

## Finite-volume options in solid regions

Each region reads its own options, `constant/<region>/fvOptions` or else
`system/<region>/fvOptions`, and applies those that act on `h`, as described in
[fv-options.md](fv-options.md): `scalarSemiImplicitSource`,
`limitTemperature` and `fixedTemperatureConstraint` (validated below), and
`jouleHeatingSource`. Options that need a flow field (`buoyancyEnergy`,
`viscousDissipation`, momentum sources) have nothing to act on in a solid.
Fluid regions take every option of the compressible solvers; a region of
melting ice (the windshieldDefrost tutorial) is a fluid region with
`solidificationMeltingSource`.

`jouleHeatingSource` (as the `jouleHeatingSolid` tutorial) heats a solid
by an electric current. Each time the energy equation is assembled it
solves `laplacian(sigma, V) = 0` for the electric potential
`jouleHeatingSource:V` (solver `jouleHeatingSource:V`, `...:VFinal` on the
final outer corrector; relaxed as an equation if a factor is given) and adds
`sigma |grad V|^2` to the energy equation. The electrical conductivity
`jouleHeatingSource:sigma` is read from the start time, or given as a
Function1 of temperature (`sigma` in the coefficients, for example a
`table`), which is evaluated in every cell and on every boundary face. Both
fields are written with the solution. `anisotropicElectricalConductivity
yes` is refused.

## Heat transfer between overlapping regions (interRegion options)

`constantHeatTransfer` couples two regions that occupy the same space, for
example a porous heat exchanger and the air flowing through it (the
`heatExchanger` tutorial). It works in solid and fluid regions alike. The
two regions each list one option, naming the other with `nbrRegion` and
`nbrModel`; exactly one has `master true` (the default).

- Mapping (`interpolationMethod cellVolumeWeight`, the only one
  supported): every cell is split into tetrahedra and the exact
  intersection volumes with the other region's cells are computed once
  (`vela/mesh/cell_volume_weights.hpp`). A cell's mapped temperature is the mean
  of the overlapping cells' temperatures weighted by the intersection
  volumes, normalised by their sum, so a partly covered cell gets the full
  mapped value. A cell that overlaps nothing keeps its own temperature, so
  its source is zero.
- The master's heat transfer coefficient (W/m^3/K) is `AoV` (a cell field
  of the master region's start time, 1/m) times a coefficient in W/m^2/K:
  - `constantHeatTransfer`: `htcConst`, a cell field of the start time.
  - `variableHeatTransfer`: the neighbour region's `Nu*kappaEff/ds`,
    mapped, with `Nu = a*Re^b*Pr^c`, `Re = |U|*ds*rho/mut` and
    `kappaEff = Cp*(alpha + alphat)` of the neighbour (a turbulent fluid
    region). `a`, `b`, `c`, `ds` and `Pr` are read by the master.
  - `tabulatedHeatTransfer`: a 2-D table (`file`, OpenFOAM's
    interpolation2DTable list `( (x ((y value) ...)) ...)`, `$FOAM_CASE`
    expanded) of the region's own `|U|` (x) and the neighbour's mapped
    `|U|` (y), interpolated linearly and held at the end values outside
    the table (`outOfBounds` `warn` or `clamp`). Both regions are fluids.

  The variable and tabulated coefficients are recomputed once per time step
  (iteration), when the first of the two regions assembles its energy
  equation, from the fields as they are at that moment. The slave maps the
  master's coefficient with the same weights. A cell of the master that
  overlaps nothing gets a mapped value of 0.
- Each region's energy equation gets `htc*(Tmapped - T)` per unit
  volume, explicit. With `semiImplicit yes` it is
  `htc*(Tmapped - T) + htc/Cp*h - fvm::Sp(htc/Cp, h)`.
- Regions are solved in order (fluids, then solids), so a later region
  sees the temperatures an earlier one just computed, as OpenFOAM does.

`tabulatedNTUHeatTransfer` is refused by name, as are `Tnbr`, `U` and
`UNbr` other than `T` and `U`. Cells that only touch a cell of the other region (a shared face, no
common volume) are not mapped, as in OpenFOAM: overlaps below 1e-6 of the
smaller cell's volume are dropped.

`interRegionExplicitPorositySource` (in a fluid region, `nbrRegion` a
fluid region) applies a `DarcyForchheimer` porosity model that lives in
the neighbour region to this region's momentum equation, as OpenFOAM
v1912 does at every assembly:

- this region's `U`, `rho` and `mu` are mapped to the neighbour's cells
  (cell-volume weights; 0 where a cell overlaps nothing);
- the resistance (`d`, `f`, negative components replaced by
  `-value*max`, `coordinateSystem`) is assembled in the neighbour region
  over the cell zone v1912 creates for it, which lists the neighbour cell
  of every internal face: a cell counts once per internal face it is the
  neighbour of, and a cell that is the neighbour of none (such as cell 0)
  gets no resistance;
- the diagonal and source, both volume-integrated in the neighbour
  region, are mapped back with this region's weights.

Other porosity models, field names other than `U` and `thermo:mu`, and
incompressible use are refused. The `heatExchanger` tutorial runs with
polynomial air and water, MRF in the air, `constantHeatTransfer` and its
`porosityBlockage`.

## Coupling with an external program (externalCoupled)

The `externalCoupled` function object of OpenFOAM's
`externalCoupledHeater` tutorial runs in both multi-region solvers. It
exchanges boundary values of chosen patches with another program through
files in `commsDir` and a lock file `OpenFOAM.lock`:

```
functions
{
    externalCoupled
    {
        type            externalCoupled;
        libs            (fieldFunctionObjects);
        commsDir        "<case>/comms";
        initByExternal  true;      // the other program sends the first values
        calcFrequency   4;         // exchange every 4th iteration / time step
        log             true;      // log the lock-file handshake
        regions
        {
            "(topAir|heater)"      // the matching regions, joined by _ in the directory name
            {
                coupleGroup        // a patch name or a patch group (inGroups)
                {
                    writeFields (T);
                    readFields  (T);
                }
            }
        }
    }
}
```

On the first exchange the patch geometry is written to `patchPoints` and
`patchFaces` in `<commsDir>/<regions>/<group>/` (when missing), as
OpenFOAM's `createExternalCoupledPatchGeometry` writes them. After the
first iteration and then every `calcFrequency`-th one, `<field>.out` is
written (one line per face, the patches in region and patch order: `value
snGrad` on a `fixedValue` patch, `value snGrad refValue refGradient
valueFraction` on a `mixed` one), the lock file is removed, and the run
waits (`waitInterval`, `timeOut`) until the other program creates it
again; `<field>.in` is then read (`refValue refGradient valueFraction` per
`fixedValue` face, the five `.out` columns per `mixed` face) and applied.
With `initByExternal` the first exchange starts by waiting for the lock
and reading `<field>.in`. A lock file containing `action=writeNow`,
`action=nextWrite` or `action=noWriteNow` stops the run as in OpenFOAM; at
the end the data files are removed and the lock file reads `status=done`.
As in OpenFOAM (`Time::stopAt`), a stop takes effect after the next time
step: `writeNow` runs one more step, writes it and stops.
The exchanged fields are the scalar fields of the regions (T in the
tutorial) on `fixedValue`, `mixed` and `externalCoupled` patches; other
conditions (`externalCoupledTemperature` included: it reports the wall heat
flux of single-region compressible solvers), `executeControl` and more
than one `externalCoupled` object are refused.

Decomposed runs work as in OpenFOAM: the master processor handles the lock
file and writes and reads the data files. A patch's rows in `<field>.out`
are those of processor 0, then 1, and so on, and each processor takes its
own rows from `<field>.in` in the same order. `patchPoints` merges the
points that processors share on a patch (a shared point is listed with the
lowest processor that has it), and `patchFaces` numbers the faces' points
in that merged list.

The same function object runs in the single-region solvers (OpenFOAM's
`externalCoupledSquareBendLiq` tutorial with rhoPimpleFoam), through the
function object list (so `executeControl` applies there); the solver's own
region adds no directory level (`<commsDir>/<group>/`). Two conditions
belong to it:

- `externalCoupled`: a mixed condition whose `.out` lines start with the
  header `# Values: value snGrad refValue refGrad valueFraction` and whose
  `.in` lines have the same five columns (the last three are used);
- `externalCoupledTemperature` (energy solvers): `.out` lines `area T qDot
  htc` after the header `# Values: area Twall qDot htc` (`outputTemperature
  wall`, the default) or `... Tfluid ...` (`outputTemperature fluid`, the
  cell temperature), with qDot = alphaEff snGrad(he) and htc = |qDot| /
  |Twall - Tfluid| where that difference exceeds 1e-3 K (`htcRefTemperature
  user` takes `Tref` as the fluid temperature); `.in` lines `refValue
  refGradient valueFraction`. Without `refValue` it starts from `value`
  with valueFraction 1.

Both write their coefficients back at write times. Other function objects are not run in multi-region
cases yet (they are reported as ignored).

## Decomposed runs

Multi-region cases run decomposed as OpenFOAM's do:

```
decomposePar -allRegions
mpirun -np <n> vela -parallel
reconstructPar -allRegions
```

Every region is split over all processors (each region needs a
`decomposeParDict`, in `system/` or `system/<region>/`). Solid regions get
processor patches like the fluid solvers (see [parallel.md](parallel.md)).
The coupled temperature condition samples the neighbour region's patch over
all processors: at start-up every processor gathers the face centres of the
sample patch from all processors (in rank order) and picks the nearest, and
each time the condition is updated the sample faces' cell temperatures and
`kappa*deltaCoeffs` are gathered the same way. A coupled patch may therefore
be split differently from the patch it samples. Diffusion numbers and the
logged min/max T are reduced over all processors. `constantHeatTransfer`
is refused in decomposed runs for now.

## Reacting fluid regions

In `chtMultiRegionFoam` (transient), a fluid region with a multi-component
mixture (`multiComponentMixture`, `reactingMixture`) carries its species and
combustion model as `reactingFoam` does (the reverseBurner tutorial):
`constant/<region>/combustionProperties` (`laminar`, `PaSR`, `EDC`, or
`none`) and `chemistryProperties`, one equation per specie but the inert one
after momentum (`div(phi,Yi_h)` multivariate scheme, `muEff` diffusion,
solver `Yi`, relaxed as `<specie>` or `<specie>Final`), and `Qdot` in the
energy equation, which keeps its own `div(phi,h)` scheme. `Qdot` (and the
combustion model's `kappa`) are written. File paths in the chemistry
dictionaries may start with `$FOAM_CASE` (the case, not the region).
Coupled walls take the conductivity and heat capacity of the mixture at
each face's composition. `chtMultiRegionSimpleFoam` keeps the composition
frozen, as v1912 does. interRegion heat transfer next to multi-component
mixtures is refused.

## Two-phase Euler fluid regions (chtMultiRegionTwoPhaseEulerFoam)

`vela` runs `chtMultiRegionTwoPhaseEulerFoam` (the solidQuenching2D
tutorial): solid regions as in `chtMultiRegionFoam` and fluid regions that
are reacting two-phase Euler systems (`constant/<region>/phaseProperties`,
`thermophysicalProperties.<phase>`, `turbulenceProperties.<phase>`; see
[multiphase.md](multiphase.md) for the models). Each outer corrector solves
every fluid region with the reacting two-phase Euler algorithm (alpha,
`pU` or `pUf` with `faceMomentum`, energy with `nEnergyCorrectors`,
turbulence on every outer corrector) and then the solids. The number of
outer correctors comes from the case's own `system/fvSolution` `PIMPLE`,
the rest of the controls from the region's. The Courant number is
0.5 max(sum|phi|, sum|phi1|, sum|phi2|)/V dt over the fluid regions.

The wall between a solid and the fluid takes
`compressible::turbulentTemperatureTwoPhaseRadCoupledMixed` on both sides,
on the temperature of one phase (`T.liquid`, with `otherPhase`); the other
phase copies it (`copiedFixedValue`). On the solid side
(`kappaMethod solidThermo`, `region solid`) the wall temperature mixes the
two phases' cell temperatures weighted by alpha kappaEff deltaCoeffs; on the
fluid side (`kappaMethod phaseSystem`, `region fluid`) the other phase and
the solid both drive the wall. `qr` and `qrNbr` must be `none`. As in
v1912 the fluid region's coupled temperatures keep their file values until
the first energy corrector, so the first wall-boiling update sees them.
Single-phase coupling conditions next to a two-phase region, external wall
conditions in it, and non-reacting two-phase systems are refused.

## One energy matrix across regions (v2412 useImplicit)

In an OpenFOAM v2412 case (the controlDict banner says v2412),
`compressible::turbulentTemperatureRadCoupledMixed` with `useImplicit true`
on both sides of a fluid-solid interface makes chtMultiRegionFoam solve the
energy of all regions together, as v2412's `fvMatrixAssembly` does (the
2DImplicitCyclic tutorial). In each outer corrector every fluid region
solves rho and U, then assembles its relaxed and constrained energy
equation without solving it. Every solid assembles its own the same way.
The matrices then go side by side, fluids first and then solids. Each pair
of coupled faces becomes a face between the two regions' cells. On each
side's row, the patch's internal coefficient goes onto the diagonal, minus
that coefficient onto the other region's cell, and the patch's source
`alpha deltaCoeffs magSf vf (he_nbr(Tw) - he(Tw))` onto the right-hand side.
The patch's own boundary coefficients stay out. One linear solve follows,
with the first fluid region's (non-final) `h` controls, logged as "Solving
energy coupled regions". Then every region's thermo is corrected, and each
fluid runs its pressure correctors and turbulence.

As in v2412, the wall temperature `Tw` in that source is the value that T's
last evaluation left on the patch. That is the one evaluated after the
previous coupled solve, from the cells before the thermo correction (the
file's value in the first step), so it lags the coefficients by one solve.
Plain `cyclic` patches are allowed in fluid regions (cyclicAMI and
processorCyclic are still refused).

Refused with useImplicit: steady runs, OpenFOAM 13 cases and solidFoam,
`nOuterCorrectors` above 1, externalCoupled, fluids without PIMPLE,
multi-species fluids, `qr`/`qrNbr` radiation, `thermalInertia`,
`thicknessLayers`, decomposed runs, two-phase Euler regions, a coupling
where only one side is implicit, and patches of different sizes.
The residual that v2412 logs for the joint solve is normalised differently
from Vela's (its factor is many times smaller on the same matrix, for
reasons not yet found). The answer is the same at tight tolerances, but
iteration counts differ at loose ones.

## Not yet supported

Refused by name until implemented: the other `interRegion` options (see
above), and `constantHeatTransfer` in decomposed runs; radiation models
other than `opaqueSolid` in solids and other than P1, fvDOM and viewFactor in
fluids; `thermalInertia` in decomposed runs; `kappaMethod` other than the region's own
(`solidThermo`, `fluidThermo`); non-cartesian coordinate systems of
anisotropic solids; offsets between mapped
patches; cyclic patches in solid regions, and cyclicAMI or processorCyclic
patches in fluid regions; time schemes other than Euler (and
`steadyState` in solids); `energyCoupling` loops with two-phase Euler
fluid regions or in solidFoam; function objects other than
`externalCoupled` and `scalarTransport` (in fluid regions, with
`region`). Fluid
regions support what the buoyant solvers do (see
[heat-transfer.md](heat-transfer.md)).

`lumpedMassWallTemperature` (fluid and solid regions) is a wall of lumped
heat capacity `mass` x `Cp`: as v1912, its temperature changes once per
time step, when the energy equation is first assembled (not at the
start), by `-Q dt/(mass Cp)` with `Q` the sum of `kappa snGrad(T)` times
the face areas over the patch, and the patch is then a fixed value. A
restart takes the wall temperature from `value`.

## Validation

`tests/cht/cht_validation.sh` builds a multi-region case the way the
`multiRegionHeater` tutorial is built (blockMesh, topoSet cell zones,
`splitMeshRegions -cellZones`): three solids of conductivity 80, 8 and 20
side by side, a 500 K wall under the heater and 300 K / 400 K ends. It runs
OpenFOAM v1912 and `vela -strict` and compares T in every region:

| Case | Solver | Max relative difference |
|---|---|---|
| steadySolids (30 iterations, h relaxed 0.7) | chtMultiRegionSimpleFoam | 2e-12 |
| transientSolids (40 steps of 50 s) | chtMultiRegionFoam | 2e-12 |
| adaptiveSolids (`maxDi 2`, 128 steps) | chtMultiRegionFoam | 2e-12, identical time steps |
| anisotropicSolids (rightSolid `constAnIso` kappa (20 5 1), axes turned 30 degrees) | chtMultiRegionSimpleFoam | 2e-12 |
| anisotropicTransient (kappa (200 50 10), `maxDi` set by that solid, 330 steps) | chtMultiRegionFoam | 7e-12, identical time steps |
| heatSourceSolids (heat source, limitTemperature, fixedTemperatureConstraint) | chtMultiRegionSimpleFoam | 3e-12 |
| heatSourceTransient (same options, two outer correctors) | chtMultiRegionFoam | 3e-12 |
| jouleHeating (`jouleHeatingSolid` tutorial, 20 iterations) | chtMultiRegionSimpleFoam | T 2e-12, V identical |
| jouleHeatingSigmaT (sigma a table of T) | chtMultiRegionSimpleFoam | T 2e-12, V 7e-12 |
| jouleHeatingTransient (20 steps of 20 s) | chtMultiRegionFoam | T 2e-12, V identical |
| fluidRoom (buoyantPimpleFoam hotRoom as a fluid region, kEpsilon) | chtMultiRegionFoam | 2e-8 |
| fluidRoomOuter (the same, two relaxed outer correctors) | chtMultiRegionFoam | 3e-7 |
| fluidCavity (buoyantSimpleFoam buoyantCavity, kOmegaSST, from OpenFOAM's iteration 20) | chtMultiRegionSimpleFoam | 4e-7 |
| interRegionSolids (two overlapping solids, constantHeatTransfer, 20 iterations) | chtMultiRegionSimpleFoam | 4e-14 |
| interRegionTransient (the same, semiImplicit, part of one region outside the other, 40 steps) | chtMultiRegionFoam | 4e-13 |
| interRegionFluid (a hot solid block, the master, inside the hotRoom air) | chtMultiRegionFoam | air U 4e-9, T 3e-11; block 1e-14 |
| interRegionVariable (the same block with variableHeatTransfer from the air's turbulent flow; semiImplicit in the air) | chtMultiRegionFoam | air U 5e-9, T 8e-11; block 1e-11 |
| interRegionTabulated (the hotRoom air and a shifted copy of it, tabulatedHeatTransfer on both velocities) | chtMultiRegionFoam | U 3e-8, T 3e-11 |
| multiRegionHeater (the tutorial to t = 0.02: two fluids, three solids, contact layers, adjustable time step) | chtMultiRegionFoam | 2e-9 (air U), else below 4e-11; identical time steps |
| externalCoupledSolids (heater wall `fixedValue` and rightSolid end `mixed` coupled to an external program every 3 iterations, `initByExternal`) | chtMultiRegionSimpleFoam | 2e-12; exchanged files 1e-11, geometry identical |
| externalCoupledTransient (the same in time, 20 steps of 50 s) | chtMultiRegionFoam | 2e-12; exchanged files 1e-11, identical time steps |
| externalCoupledWriteNow (the same, the external program asks for `writeNow` after step 7: step 8 is written and the run stops) | chtMultiRegionFoam | 2e-12; exchanged files 5e-12, identical time steps |
| heatExchanger (the tutorial on a coarser mesh without its porosity source, 1 iteration: MRF, polynomial thermo, constantHeatTransfer next to touching cells) | chtMultiRegionSimpleFoam | U 2e-12, T 3e-15 |
| heatExchangerPorosity (the same with the tutorial's interRegionExplicitPorositySource) | chtMultiRegionSimpleFoam | U 2e-12, T 3e-15 |
| fluidRoomPolynomial (fluidRoom with polynomial air) | chtMultiRegionFoam | 2e-8 |
| externalCoupledHeater (the tutorial, its `energyCoupling` loops from iteration 3 with `onLoop` firing externalCoupled every 4th pass, 9 iterations, 15 exchanges) | chtMultiRegionSimpleFoam | 2e-8; exchanged files 1e-8, geometry identical |
| externalCoupledHeaterConverged (the same with `convergence { h 1; }`: each loop stops at once and fires `onConverged`) | chtMultiRegionSimpleFoam | 2e-8; exchanged files 4e-9 |
| externalCoupledHeaterPimple (chtMultiRegionFoam's externalCoupledHeater with 2 outer correctors and 3 `energyCoupling` passes after the first) | chtMultiRegionFoam | exchanged files 6e-11 |
| wallSolids (external walls in all three modes, layers and emissivity, contact layers between two solids) | chtMultiRegionSimpleFoam | 3e-12 |
| wallSolidsInertia (multiRegionHeaterRadiation-like, `thermalInertia` on every coupled wall) | chtMultiRegionFoam | 3e-12 |
| lumpedSolids (transientSolids with a `lumpedMassWallTemperature` wall starting 100 K above the solid) | chtMultiRegionFoam | 3e-12 |
| fluidRoomLumped (fluidRoom with lumped-mass ceiling and heater walls, kEpsilon) | chtMultiRegionFoam | 2e-8 |
| externalSolarLoad (the tutorial: viewFactor with two bands, solarLoad inside with reflected rays, external walls; 3 steps) | chtMultiRegionFoam | 4e-9 |
| externalSolarLoadSolar (the same with `radiationModel solarLoad`) | chtMultiRegionFoam | 4e-9 |
| solarBeamWithTrees (the tutorial: fvDOM in two bands, absorbing tree zones, the sun's beam through the open sides; 3 steps) | chtMultiRegionFoam | 1e-9 (air T deviation 1e-10) |
| reverseBurner (the tutorial to t = 5e-4, lit at once in lean premixed methane: one-step chemistry, PaSR, kEpsilon gas; steady steel solid with an external wall) | chtMultiRegionFoam | gas 1e-9 (species 4e-9, Qdot 2e-9, nut 7e-7), solid 5e-10; identical time steps |
| windshieldCondensation (the tutorial's dictionaries on a 2-D box: humid cabin air over a 260 K windshield, `humidityTemperatureCoupledMixed` with a 0.1 um film, H2O by `scalarTransport`; 100 steps) | chtMultiRegionFoam | cabin T 2e-11, H2O 5e-10, film 9e-11; glass 7e-14 |
| windshieldEvaporation (the same with a warm 290 K wall, a 10 um film and drier air) | chtMultiRegionFoam | cabin T 2e-12, H2O 2e-10, film 3e-13 |
| iceMelting (windshieldDefrost's cabin and ice dictionaries on a 2-D box: warm air next to ice at 274 K, `solidificationMeltingSource`; 20 steps. v1912 blows up on the tutorial's own mesh) | chtMultiRegionFoam | ice 1e-11 (alpha1 3e-12), air 6e-8 |

`tests/cht/two_phase_euler_validation.sh` runs the solidQuenching2D
tutorial (a 1123 K steel block quenched in 333 K water: film boiling with
all six film models, faceMomentum, mixtureKEpsilon, IshiiZuber drag,
thermal phase change) with tight solvers for 20 steps of 1e-5 s in both
codes: water fields within 3e-8 (U.gas, T.gas), solid T 3e-10. Its must-fail
control changes Bromley's `L` by 0.1 %; VelaCFD runs twice and must write
identical bytes.

`tests/cht/implicit_coupling_v2412_validation.sh` checks the v2412 coupled
energy solve on a case made in the script
(`tests/cht/make_implicit_coupling_v2412_case.py`). A solid and a gas sit
side by side, each with its own blockMesh, and the gas is split by a cyclic
baffle pair. It runs 20 steps of 10 s, so the heat crosses the interface.
Both regions' T at 100 s and 200 s, with useImplicit true and false, match
references that OpenFOAM v2412 computed (in
`tests/cht/data/implicitCouplingV2412`) to 3e-14. Its must-fail control
compares the explicit run with the implicit reference, which differ by
6e-3 of the temperature rise.

Decomposed runs (`decomposePar -allRegions`, `mpirun -np N vela -parallel`,
`reconstructPar -allRegions`) are compared with OpenFOAM's decomposed run
when MPI is available: transientSolids on 2 processors, steadySolids on 3,
heatSourceSolids and anisotropicSolids on 2 (2e-12 to 5e-12), fluidRoom on 4 (2x1x2, kEpsilon;
U 1e-8, T 1e-11) and multiRegionHeater on 2 (topAir U 9e-10, else below
1e-11), each with its must-fail control.

The externalCoupled cases run `tests/cht/external_slave.py` beside each
solver: it sends the first values, archives every `.out` it receives
(compared between the two codes) and answers each face's value + 10 K
(with refGradient -50 and valueFraction 0.5 on `mixed` faces).

Fluid regions compare T, U, p_rgh, p and the turbulence fields. Each
comparison has a must-fail control (one region's conductivity x 1.001, the
applied voltage x 1.001 in the Joule heating cases, the air's viscosity
x 1.001 in the fluid cases, `htcConst` x 1.001 in the interRegion cases, or
the film thickness or `L` x 1.001 in the humidity cases,
must fail), and a determinism gate runs the transient case twice with
binary output (identical bytes) and once with a conductivity changed by one
ULP (different bytes). The ctest `test_cht_multi_region` solves a
two-material bar on any device and checks the exact piecewise-linear
profile; `test_cell_volume_weights` checks the intersection volumes of
tetrahedra and of two box meshes against exact values.
