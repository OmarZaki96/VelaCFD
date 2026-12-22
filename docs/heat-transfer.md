# Buoyant flow with heat transfer

`vela` runs a case whose `system/controlDict` names
`application buoyantBoussinesqSimpleFoam;` (steady, SIMPLE) or
`application buoyantBoussinesqPimpleFoam;` (transient, PIMPLE) with
VelaCFD's Boussinesq solvers (`src/solvers/boussinesq.cpp`). They cover
buoyancy-driven, incompressible flow with heat transfer on a static mesh,
as OpenFOAM v1912's solvers of the same names do. The algorithm follows
OpenFOAM's published one; no OpenFOAM code is copied.

`application buoyantSimpleFoam;` and `application buoyantPimpleFoam;` run
the compressible buoyant solvers (`src/solvers/buoyant.cpp`); see
[below](#the-compressible-buoyant-solvers).

## What the Boussinesq solvers solve

- **Density**: the kinematic density `rhok = 1 - beta (T - TRef)` drives
  the buoyancy. `beta`, `TRef`, the laminar Prandtl number `Pr` and the
  turbulent one `Prt` are read from `constant/transportProperties`,
  besides `transportModel Newtonian` and `nu`.
- **Pressure**: the solved pressure is `p_rgh = p - rhok g.h` (kinematic,
  m^2/s^2). `g` comes from `constant/g`, the optional reference height from
  `constant/hRef`. `p = p_rgh + rhok g.h` is written; when `p_rgh` has no
  fixed level, `p` is shifted to `pRefValue` at `pRefCell` and `p_rgh`
  follows.
- **Momentum**: as `simpleFoam` / `pimpleFoam`, solved (when
  `momentumPredictor` is on) against
  `reconstruct((-ghf snGrad(rhok) - snGrad(p_rgh)) |Sf|)`.
- **Temperature**: `ddt(T) + div(phi, T) - laplacian(alphaEff, T) ==
  fvOptions(T)` with `alphaEff = nu/Pr + alphat` and `alphat = nut/Prt`,
  relaxed with the `T` equation factor, solved after the momentum predictor
  and before the pressure correction, as OpenFOAM does.
- **Pressure correction**: the buoyancy flux
  `phig = -rAUf ghf snGrad(rhok) |Sf|` joins `phiHbyA`; `fixedFluxPressure`
  walls take the gradient that matches it; after the solve
  `U = HbyA + rAU reconstruct((phig - flux)/rAUf)` with the flux of the
  relaxed `p_rgh`. The transient solver adds `rAUf ddtCorr(U, phi)` and,
  like OpenFOAM, does not call `adjustPhi`.
- **Turbulence**: every incompressible RAS and LES model VelaCFD has, on the
  laminar `nu` (no buoyancy production term, as in v1912's standard models).
- **alphat walls**: `alphatJayatillekeWallFunction` (thermal law of the
  wall, with the y+ of the `nut` wall function on the patch, or from the
  wall shear otherwise); `calculated` and fixed-value patches.

The p_rgh building blocks (gravity, `gh`/`ghf`, the momentum solve with the
face force and the p_rgh corrector) are shared with `interFoam` in
`src/solvers/p_rgh.cpp`, so the region solvers of multi-region cases can
reuse them.

## The compressible buoyant solvers

`buoyantSimpleFoam` (steady) and `buoyantPimpleFoam` (transient) are the
rho solvers of [compressible.md](compressible.md) (thermophysical models,
energy equation in h or e, continuity, RAS and LES turbulence with
`alphat` wall functions) solving for `p_rgh = p - rho g.h` (Pa):

- **Fields**: `p` is read as the thermodynamic pressure and written; `rho`
  always comes from the thermo (not read, not written), as in v1912.
  At start-up `p_rgh = p - rho gh`; the transient solver shifts `p` to
  `pRefValue` at `pRefCell` when `p_rgh` has no fixed level.
- **Momentum**: `ddt(rho, U) + div(phi, U) + divDevRhoReff(U)`, relaxed,
  solved (with `momentumPredictor`) against
  `reconstruct((-ghf snGrad(rho) - snGrad(p_rgh)) |Sf|)`.
- **Energy**: the rho solvers' equation with `rho (U.g)` on the right-hand
  side (the steady form with `div(phi, K)` or `div(phi, Ekp)`).
- **Pressure**: `phig = -rhorAUf ghf snGrad(rho) |Sf|`;
  `phiHbyA = flux(rho HbyA)` (+ `rhorAUf ddtCorr(rho, U, phi)` in the
  transient solver) + `phig`; `fixedFluxPressure` from the mass flux; then
  - steady: `laplacian(rhorAUf, p_rgh) == div(phiHbyA)` with `adjustPhi`;
    in a closed volume `p` takes its level from `pRefValue` (incompressible
    equation of state) or from the initial mass; `rho = thermo.rho()`
    relaxed with the `rho` field factor;
  - transient: `ddt(rho) + psi correction(ddt(p_rgh)) + div(phiHbyA) -
    laplacian(rhorAUf, p_rgh)`, `pressureControl` limits on `p`, the level
    from the initial mass when `p_rgh` has no fixed level, `correctRho`,
    the continuity equation and `dpdt`.
  - `U = HbyA + rAU reconstruct((phig -+ flux)/rhorAUf)` with the flux of
    the relaxed `p_rgh`.
- **Time schemes**: Euler and backward; buoyantPimpleFoam also
  `CrankNicolson <ocCoeff>` (as rhoPimpleFoam, with `ddt(p_rgh)` keeping its
  own `ddt0` apart from `dpdt`'s `ddt0(p)`; restarts read them back). Local
  time stepping is refused, and Crank-Nicolson in the other buoyant solvers
  and fluid regions.

The building blocks (`BuoyantSolver::correctPressureBuoyant`,
`addEnergySource`, `pRghFromP`, and the rho solvers' momentum, energy,
continuity and turbulence steps) are public, so a fluid region of a
multi-region solver can drive them in its own order.

## Radiation

`buoyantSimpleFoam`, `buoyantPimpleFoam` (and the fluid regions of
multi-region cases) read `constant/radiationProperties` as OpenFOAM does:

```
radiation       on;
radiationModel  P1;
solverFreq      1;
absorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs
{
    absorptivity    absorptivity    [0 -1 0 0 0 0 0] 0.5;
    emissivity      emissivity      [0 -1 0 0 0 0 0] 0.5;
    E               E               [1 -1 -3 0 0 0 0] 0;
}
scatterModel    none;
sootModel       none;
```

- **P1**: the incident radiation `G` (field file `0/G`) solves
  `laplacian(gammaRad, G) - a G = -4 e sigma T^4 - E` with
  `gammaRad = 1/(3 a + sigmaEff)`, after the energy equation and the thermo update,
  on the first iteration and then every `solverFreq` time steps
  (iterations); the transient solver uses the `GFinal` solver on the final
  outer corrector. `G` is not relaxed.
- **Energy source**: `Sh = a G - E - Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4
  he/Cpv)`, `Rp = 4 e sigma`, with `sigma` computed from the physical
  constants of OpenFOAM's `etc/controlDict` (5.670408558e-8).
- **Walls**: `MarshakRadiation` (wall temperature) and
  `MarshakRadiationFixedTemperature` (`Trad`), with the emissivity from
  `constant/boundaryRadiationProperties` (`type lookup; emissivity ...;`).
- **P1 absorption**: `constantAbsorptionEmission`, or
  `multiBandAbsorptionEmission` (`absorptivity` and `emissivity` lists;
  P1 uses the first band's values and no emission source `E`). With
  several bands the walls need as many: `opaqueDiffusive` with
  `wallAbsorptionEmissionModel { type multiBandAbsorption; }`, whose first
  emissivity the Marshak condition uses (v1912 refuses `lookup` walls
  then, and so does VelaCFD, also for fvDOM).
- **P1 with greyMeanAbsorptionEmission** (multi-component thermo): `a = e`
  per cell from the listed species (mole fraction times pressure in atm
  times the polynomial in `T` or `1/T` of the side of `Tcommon`), `E =
  EhrrCoeff Qdot`; `gammaRad` is per cell, and on the boundary it takes the
  owner cell's `a` (as v1912's extrapolatedCalculated field), which the
  Marshak walls and `qr` use. The energy source re-evaluates `a` from the
  current state, as v1912's `aCont`/`eCont`. `lookUpTableFileName` other
  than `none` is refused.
- **Scattering**: `scatterModel constantScatter` (`sigma` and `C` from
  `constantScatterCoeffs` or the dictionary itself) gives `sigmaEff =
  sigma (3 - C)` in P1's `gammaRad`. fvDOM reads it but, as v1912, never
  uses it.
- **Soot**: `sootModel mixtureFractionSoot<gasHThermoPhysics>` (or
  `<gasEThermoPhysics>`; `mixtureFractionSootCoeffs { nuSoot; Wsoot;
  mappingField; }`) with the single-step reaction of fireFoam: after every
  radiation correction `soot = sootMax Y_map/Yprod0_map`, where `sootMax`
  is, as v1912, `nuSoot Wsoot/(sum_p nu_p W_p + nuSoot Wsoot)` over the
  products `p`, where `nu_p` are the reaction's coefficients normalised to
  mass per kg of fuel (`nuSoot` is used as given), and the mapping field is
  the first product by default. `0/soot` is read and `soot` is written; as v1912 it
  does not enter the radiation. Other solvers refuse it.
- **Written fields**: `G`, `a` and the radiative wall heat flux
  `qr = -gammaRad snGrad(G)`; the `wallHeatFlux` function object
  subtracts `qr`.
- **fvDOM** (finite-volume discrete ordinates, `fvDOMCoeffs { nPhi;
  nTheta; tolerance; maxIter; }`): `4 nPhi nTheta` rays on 3-D meshes, or
  `4 nPhi` rays in the x-y plane on 2-D meshes (empty z). Ray `i` with
  direction `d`, averaged direction `dAve` and solid angle `omega` solves
  `div(Ji, I) + a omega I = omega/pi (a sigma T^4 + E/4)`, `Ji = dAve.Sf`,
  with the divergence scheme `div(Ji,Ii_h)`, the solver `Ii` and the
  equation relaxation of its field `ILambda_<i>_0`. A sweep solves every
  ray in turn; a ray whose initial residual times `omega/max(omega)` is
  below `tolerance` is not solved again in that call, and the sweeps stop
  when all are below it or after `maxIter`. `G` is the sum of `omega I`.
  The rays start from `ILambda_<i>_0` in the start time, or `IDefault`.
- **greyDiffusiveRadiation** walls (emissivity from
  `boundaryRadiationProperties`): rays entering the domain take `((1 - e)
  Ir + e sigma Tw^4)/pi`, where `Ir` sums `I n.dAve` over the rays leaving
  through the face with their current values; rays leaving it are
  zero-gradient. `qr`, `qin` (and `qem`) sum `I n.dAve` over the rays with
  the wall values from before each ray's solve, as v1912.
- **fvDOM energy source**: as P1 with `Rp = 4 a sigma`: v1912's fvDOM uses
  the absorptivity for emission too and ignores `emissivity`. Before the
  first radiation solve (also after a restart) only `-E` remains.
- **fvDOM written fields**: `G`, `qr`, `qin` and every `ILambda_<i>_<band>`.
- **fvDOM bands** (`multiBandAbsorptionEmission`: per-band uniform
  `absorptivity`; `multiBandZoneAbsorptionEmission`: per-band
  `absorptivity`, replaced in the cellZones of its `zones`): every ray
  solves one intensity per band, with `wideBandDiffusiveRadiation` walls
  (per-band emissivities from `multiBandAbsorption` in
  `boundaryRadiationProperties`; `transparent` patches transmit). As
  v1912 only the first band's absorption coefficient is ever set: the
  other bands' gas neither absorbs nor emits, and each band's walls emit
  the full `sigma Tw^4`. `G` and the wall fluxes add over the bands.
- **fvDOM wide bands** (`wideBandAbsorptionEmission`; every sub-dictionary
  of `wideBandAbsorptionEmissionCoeffs` is a band with `bandLimits (l0
  l1)` [m], `EhrrCoeff` and the `species` coefficients of
  `greyMeanAbsorptionEmission`): each band's absorption comes from its own
  coefficients, and the gas and the `wideBandDiffusiveRadiation` walls emit
  the band's share of the black body, `sigma T^4 (f(l1 T) - f(l0 T))`, `f`
  the tabulated black-body fraction (linear, clamped). The emission source
  of a band is `EhrrCoeff Qdot (l1 - l0)/sum(l1 - l0)`; the energy source
  sums the bands' `a G - E` and `Rp = 4 sigma a (f(l1 T) - f(l0 T))` at the
  current temperature. As v1912 the n-th species entry of every band
  belongs to the n-th species of the first band.
- **fvDOM sun beam** (`useExternalBeam true`, `spectralDistribution` and
  `solarCalculatorCoeffs` with a fixed or tracked sun and the
  constant, fair-weather or theoretical-maximum load; 3-D meshes): the rays
  are turned so that one points along the sunlight, as v1912 (first the
  rotation taking y onto the sun direction, then, at start-up and each
  time the tracked sun moves, the one taking the nearest ray onto it), and
  on that ray every wall face emits `t Edn f_band/|dAve|` on top of its
  diffuse part, `t` its transmissivity. The sun direction follows v1912's
  arithmetic exactly, because several rays are equally close to it and
  round-off picks the beam ray.
- **viewFactor** (grey diffuse surface-to-surface exchange,
  `viewFactorCoeffs { smoothing; constantEmissivity; }`): between the
  agglomerated wall faces of OpenFOAM's `faceAgglomerate` and
  `viewFactorsGen`, whose files `constant[/<region>]/finalAgglom`,
  `globalFaceFaces` and `F` (ascii) VelaCFD reads; run those utilities as
  in the tutorials first. Every agglomerated patch has a
  `greyDiffusiveRadiationViewFactor` condition in `0/qr`. A coarse face
  takes the area-weighted mean of `T^4` of its faces; with `smoothing`
  each row of the view factors is scaled by `1 - (S - 1)/(S + 0.001)`, `S`
  its sum (as v1912). The net fluxes solve the grey radiosity system
  `sum_j (delta_ij - F_ij (1 - e_j))/e_j q_j = sigma (T_i^4 - sum_j F_ij
  T_j^4)` (dense, factorised once), and `qr = -q` (into the wall) on every
  face of the coarse face. The gas gets no source. Emissivities come from
  `boundaryRadiationProperties`: `lookup`, or `opaqueDiffusive` with
  `wallAbsorptionEmissionModel { type solidAbsorption; }`, which takes the
  `constantAbsorptionEmission` emissivity of the solid region behind the
  wall. Solved after the energy equation on the first iteration and then
  every `solverFreq`, like the other models; `qr` is written with its
  conditions. Serial runs only for now.
  With several bands (`nBands`, emissivities per band from
  `multiBandAbsorption`) each band's system is solved in turn and the
  fluxes add up, as v1912 (every band emits the full `sigma T^4`; with
  `constantEmissivity` the system is factorised once from band 0). With
  `useSolarLoad true` (the externalSolarLoad tutorial) a solarLoad model
  (`solarLoadCoeffs`) runs inside: each band's absorbed direct and
  reflected sunlight (`qprimaryRad_<band>`, `qreflective_<band>`) is added
  to that band's external flux on the walls, as v1912. The walls are the
  patches of the `viewFactorWall` group.
- **solarLoad** (sunlight on the walls, `solarLoadCoeffs`): the direct
  beam, sky-diffuse and ground-reflected flux on every wall, split into
  the bands of `spectralDistribution` (normalised) and absorbed with each
  patch's `multiBandAbsorption` absorptivities from
  `boundaryRadiationProperties` (`opaqueDiffusive` and `opaqueReflective`
  walls absorb, `transparent` patches let the light through). The sun
  direction is `sunDirection` (`sunDirConstant`) or follows the calendar
  (`sunDirTracking`, transient runs only, recomputed when
  `sunTrackingUpdateInterval` seconds have passed since the last update,
  the clock starting at `startDay`/`startTime`); the altitude for the
  loads always comes from the calendar (`latitude`, `longitude`,
  `localStandardMeridian`, Cooper's declination and v1912's equation of
  time). Loads: `sunLoadConstant` (`directSolarRad`, `diffuseSolarRad`),
  `sunLoadFairWeatherConditions` (`A`, `B`, `C`, `groundReflectivity`) and
  `sunLoadTheoreticalMaximum` (`Setrn`, `SunPrime`, `C`,
  `groundReflectivity`). A face facing the sun is lit unless the ray from
  its centre towards the sun crosses an opaque face; as in v1912 the ray
  starts 0.5% of the mesh's bounding-box diagonal away from the face, and
  faces are split into triangles from their largest internal angle (as
  OpenFOAM's `face::triangles`), which decides shadows cast by warped
  faces. Reflected rays (`useReflectedRays true`, `reflecting { nPhi;
  nTheta; }`): sunlight hitting `opaqueReflective` walls (specular part
  `(1 - fd)(1 - absorptivity)`) leaves in the nearest of `4 nPhi nTheta`
  discrete directions; every absorbing, non-reflecting opaque face looks
  back along each used direction it faces and, if the first wall it sees
  is a reflecting face sending light in that direction, absorbs
  `Edn r a (d.n)` per band, written as `qreflective_<band>` and added to
  `qr` (or to `Ru` where `qr` is not coupled), as v1912. The total is written as `qr` on wall patches when
  `wallCoupled` is true (zero otherwise) and the direct part of each band
  as `qprimaryRad_<band>`. Light absorbed by any other surface (every
  wall when `wallCoupled` is false, and non-wall patches) heats the cell
  next to the face, as OpenFOAM's `Ru` source in the energy equation. As v1912 with a fixed sun direction, the
  theoretical-maximum load leaves the sun's altitude out of the
  ground-reflected part. The gas itself absorbs nothing. Serial runs only.

- **laserDTRM** (a laser beam as discrete transfer rays, the model of
  v1912's icoReactingMultiphaseInterFoam; other solvers load it with
  `libs (laserDTRM)`, which VelaCFD accepts quietly). Its settings sit at
  the top level of `radiationProperties`: `focalLaserPosition`,
  `laserDirection` and `laserPower` (Function1s of time),
  `focalLaserRadius`, `nr` rings of `nTheta` sectors and the power
  distribution `mode` (`Gaussian` with `sigma`, `GaussianPeak` with `I0`
  and `sigma`, or `uniform`). Each sector seeds one ray at its centre
  radius, aimed down the beam; a ray is tracked cell by cell to the first
  boundary, and over each segment `ds` its intensity becomes
  `(I + ds (e sigma T^4/pi + E))/(1 + ds a)` with the cell's absorption
  `a`, emission `e` and `E` (`constantAbsorptionEmission`; `none` lets
  the beam through). The cell gains the lost intensity times the sector
  area, and the gains per cell volume, `Q` (W/m^3, written), heat the
  gas. As in v1912 the rays are seeded when the run starts and again
  after every calculation, at the time of that moment, so a calculation
  moves the rays seeded at the previous one, and a ray below 1% of its
  initial intensity stops. The seeded rays are written as the
  `DTRMCloud` cloud (positions, coordinates, origId). Rays seeded outside
  the mesh are dropped and reported. `localDensityAbsorptionEmission`
  takes `a`, `e` and `E` as the sum over `alphaNames` of `max(alpha, 0)`
  times `aCoeff`, `eCoeff`, `ECoeff`; the phase fractions are looked up by
  name (in buoyantPimpleFoam a `readFields` function object provides
  them, as in v1912). `reflectionModel ((from to to) { type ...; })`
  (or `(a and b)`, one pair): cells of the `to` phase (`alpha.to` above
  `alphaCut`, default 0.5) at the interface (unit normal
  `(alpha.to grad(alpha.from) - alpha.from grad(alpha.to))/(|...| + 1e-7/cbrt(mean V))`
  longer than 0.99, `grad(alpha.from) . grad(alpha.to) < 0`) reflect: a
  ray entering one from another zone spawns a reflected ray (specular
  about the normal interpolated cell-to-point onto the face the ray
  leaves by, intensity `rho I`, started `0.1 cbrt(V)` back) that moves in
  the same pass, and continues with `(1 - rho) I`. `rho` comes from
  `FresnelLaser` (`epsilon`), `Fresnel` (`FresnelCoeffs { nk1; nk2; }`;
  as v1912 it is given the cosine of the incidence angle as the angle)
  or `noReflection`, clipped to [0, 0.98]. 3-D meshes with wall and patch
  boundaries, serial runs; the `manual` mode and more than one reflecting
  phase pair are refused.

solarLoad in multi-region cases other than inside viewFactor
(`useSolarLoad`), non-zero `qro`, fvDOM's
`useSolarLoad` and `cacheDiv`, the sun beam in decomposed runs, 2-D meshes
whose empty direction is not z, other absorption/emission models, scatter
and soot models
are refused by name,
and so is radiation in the Boussinesq solvers (which have none in
OpenFOAM either).

## Thermal baffles

A one-dimensional thermal baffle (`compressible::thermalBaffle1D<hConstSolidThermoPhysics>`
or `<hPowerSolidThermoPhysics>` on `T`) models a thin solid sheet between the two patches that
`createBaffles` makes from internal faces, as in the circuitBoardCooling
tutorial. One side gives the sheet's `thickness`, the heat flux `qs`
released in it and the solid's properties (only `transport/kappa` matters
in a steady or transient fluid solve); the other side finds it through
`coupleGroup` or `samplePatch` (`sampleMode nearestPatchFace`). Each side
is a mixed condition updated before the energy equation is assembled:

- `refValue = Tw(other side) + qs/(2 KDs)`, `refGradient = 0`,
- `valueFraction = KDs/(KDs + KDelta)`,

with `KDs = kappa/thickness` and `KDelta = (kappa + Cp alphat) deltaCoeffs`
of the fluid next to the face. With `thermalBaffle1D<hPowerSolidThermoPhysics>`
the solid's conductivity is `kappa0 (T/Tref)^n0` (`transport/kappa0`, `n0`,
`Tref`) at the mean of the two face temperatures, re-evaluated at each
update. v1912's `hPowerThermo` writes no `thermodynamics` sub-dictionary,
so the field file `createBaffles` writes for it has to get that entry back
before OpenFOAM can read it. The patches are updated in patch order, so
the second side sees the first side's new face temperature, as in v1912.
`libs (thermalBaffleModels)` in controlDict is accepted. Baffles work in
`buoyantSimpleFoam`, `buoyantPimpleFoam`, `rhoSimpleFoam`, `rhoPimpleFoam`
and CHT fluid regions. A radiative flux on the baffle (`qr` other than
`none`), other sample modes, other solid thermo types, baffles in solid
regions and decomposed runs are refused by name.

The 3D thermal baffle (`compressible::thermalBaffle` on a `mappedWall`
pair, the circuitBoardCooling tutorial's `baffle3DRegion`) is a solid
region extruded from the baffle faces. The side that names `region`
gives `extrudeModel linearNormal` (`nLayers`, `thickness`), the solid's
`thermoType` and `mixture` (`heSolidThermo`, `constIso`) and
`radiation` (`none` or `opaqueSolid`, which adds nothing). On the first
run Vela extrudes the region mesh along the patch's outward normal and
writes `constant/<region>/polyMesh` as OpenFOAM does (same point, face
and cell order); an existing region mesh is read as it is. The region
reads `0/<region>/T`, `p` and an optional heat source `Q` (W/m3),
solves `-laplacian(alpha, h) = Q` (plus `ddt` in transient runs) with
`system/<region>/fvSolution` once per iteration just before the fluid's
energy equation, and writes `T` and `p` to `<time>/<region>`. Both
sides are coupled by mixed conditions as `turbulentTemperatureCoupledBaffleMixed`
(`kappaMethod fluidThermo` on the fluid side). `qr`/`qrNbr` other than
`none`, `thermalInertia`, `thicknessLayers`, one-dimensional or column
regions, other extrude models, `expansionRatio` other than 1, other
solid transports and decomposed runs are refused by name.

## thermoFoam: energy on a frozen flow

`application thermoFoam;` runs VelaCFD's frozen-flow energy solver
(`src/solvers/thermo_foam.cpp`, a fluid thermo with `h` or `e`). As
OpenFOAM v1912's thermoFoam:

- U, the mass flux phi (read, else `interpolate(rho U) & Sf`), rho
  (`thermo.rho()` at the start) and `K = 0.5|U|^2` never change, and dpdt
  is zero.
- The turbulence model is created but never corrected, so `alphat` keeps
  the values read from `0/alphat`, wall functions included. Without a
  `constant/turbulenceProperties` file the equation has no diffusion term
  at all.
- The energy equation is the transient one (`fvc::ddt(rho, K)` and
  `div(phi,K)`, or `div(phiv,p)` for `e`); with a `SIMPLE` dictionary in
  `fvSolution` the run is steady and its time derivatives vanish, otherwise
  it is transient with a fixed time step. The equation is solved once per
  non-orthogonal corrector with the field's own solver and relaxation
  (never the `Final` ones), followed by `thermo.correct()` and the radiation
  update; fvOptions act on it as usual.

## overBuoyantPimpleDyMFoam: overset meshes

`application overBuoyantPimpleDyMFoam;` runs buoyantPimpleFoam on overset
meshes in motion (`src/solvers/over_buoyant.cpp`, a `dynamicOversetFvMesh`
in `constant/dynamicMeshDict`), with the stencils and overset matrix rows
of [overPimpleDyMFoam](solvers.md#overpimpledymfoam-overset-meshes). As
OpenFOAM v1912's solver, on the first outer corrector of each step:

- the mesh moves, the stencil is rebuilt and every field is interpolated
  in its interpolated cells, `gh` included (it is not recomputed on the
  moved mesh). Old levels are interpolated only where OpenFOAM's
  hash-ordered field loop visits the field before its old level: on
  movingBox `U_0`, `p_0`, `K_0` and `h_0` are, `rho_0` and `p_rgh_0` are
  not;
- `rhoUf` keeps its value on faces of the old face mask and takes
  `interpolate(rho U)` elsewhere and on the boundary, `phi = Sf . rhoUf`
  is masked by the new face mask, U by the cell mask, and phi is made
  relative to the mesh motion;
- `rhoEqn` is solved as a matrix with the overset rows (solver `rho`,
  `rhoFinal`), because rho carries the overset patch.

The pressure equation follows buoyantPimpleFoam with an interpolated
`1/A` and `H`, `ddtCorr` from the old flux (not `rhoUf`) weighted by the
old face mask, no pressure reference cell, `U = cellMask (HbyA + ...)`
and `phi *= faceMask` at the end; dpdt includes `-div(meshPhi, p)`. On a
dynamic mesh dpdt is written, and read at a restart, as OpenFOAM does.
The energy keeps the overset patch type of T. Laminar flow, kEpsilon,
realizableKE and kOmegaSST (the turbulence models validated on overset
meshes) are supported; kOmegaSST's wall distance is recomputed after each
motion and then interpolated in the interpolated cells like every other
registered field, as OpenFOAM does. Other turbulence models, `correctPhi`,
`moveMeshOuterCorrectors`, radiation, MRF and internal energy are refused
by name.

## Inlet heat addition

`outletMappedUniformInletHeatAddition` (temperature, compressible
solvers) recirculates an outlet's temperature to an inlet with a heat
input: a uniform fixed value `Tout + Q/(sum(phi) Cp)` clipped to
`[TMin, TMax]` (defaults 0 and 5000 K), where `Tout` is the flux-weighted
mean temperature of `outletPatch`, `sum(phi)` its mass flow and `Cp` the
plain mean of the thermo's Cp over its faces. While the outlet flux is
not positive the inlet takes the area-weighted outlet mean. As in
OpenFOAM v1912 it is updated when the energy equation is assembled.

## Wall heat transfer coefficient

`wallHeatTransfer` (temperature, compressible solvers) couples a wall to
an ambient temperature `Tinf` through a heat transfer coefficient
`alphaWall` (W/m^2/K): a mixed condition with refValue `Tinf`, zero
refGradient and valueFraction `1/(1 + kappaEff deltaCoeffs/alphaWall)`,
where `kappaEff = Cp (alpha + alphat)` on the wall face. Give a `value`
entry: OpenFOAM v1912 aborts without one (it evaluates the condition before
the turbulence model exists); Vela starts from the cell values then.

`lumpedMassWallTemperature` (the buoyantPimpleFoam hotRoom tutorial's
ceiling) works outside multi-region cases too: a wall of lumped heat
capacity `mass` `Cp` whose uniform temperature changes once per time step,
at the first energy equation, by -Q/(mass Cp) deltaT with Q the sum of
kappaEff snGrad(T) magSf over the patch (all processors); kappaMethod
fluidThermo only.

## Not supported yet

- Radiation models other than P1, fvDOM, viewFactor, solarLoad and laserDTRM (see
  [above](#radiation)).
- Non-Newtonian `transportModel`s in the Boussinesq solvers (refused).

## Validation

`tests/heatTransfer/openfoam_validation.sh <build-dir>` runs OpenFOAM v1912
and `vela -strict` with tight linear-solver tolerances and compares U,
p_rgh, p, T, phi, and alphat, nut and k, epsilon or omega where the case has
them (gate: 1e-7 of the largest value for the Boussinesq solvers, 1e-6 for
the compressible ones). Each case has a must-fail control with nu (mu)
changed by 0.1%; determinism gates repeat hotRoomSimple and
hotRoomCompressible with binary output and check that one ULP of nu (mu)
changes the bytes. Two radiation cases (the hotRadiationRoom tutorial and
a hotRoom with P1, emission, a fixed-temperature ceiling, `solverFreq 2`
and two outer correctors) also compare `G` and `qr` on every wall, with
the absorption coefficient changed by 0.1% as their control, and a
`wallHeatFlux` run checks the subtraction of `qr` (control: `qr none`).
Four fvDOM cases compare `G`, several rays and `qr`: the
hotRadiationRoomFvDOM tutorial (coarsened), a variant with 32 rays, grey
walls, emission and at most 3 sweeps, the thermocoupleTestCase tutorial
(transient, continued from OpenFOAM's t = 0.2 so the rays restart from
their files) and the same on a 2-D mesh; they agree to about 1e-11 (rays
1e-15 after one step). circuitBoardBaffle1D runs the circuitBoardCooling
tutorial with its 1D baffle for 20 iterations (T to ~1e-10, the other
fields ~1e-9); its control scales the baffle's conductivity by 0.1% (the liquid's absorption coefficient in the two-phase setups).
circuitBoardCooling runs the whole tutorial (1D baffle and 3D baffle
region) for 10 iterations and also compares the region's T (~1e-9); its
control scales the region's heat source by 0.1% (the liquid's absorption coefficient in the two-phase setups).

`tests/heatTransfer/laser_dtrm_validation.sh` runs buoyantPimpleFoam hotRoom
(coarsened, laminar) with a laserDTRM beam in five setups (Gaussian; a
uniform beam whose focus moves and whose power rises, with emission and
`solverFreq 2`; GaussianPeak with rays absorbed below 1%; a liquid pool
and a liquid ball read with readFields, with localDensityAbsorptionEmission
and FresnelLaser or Fresnel reflection): the fields and
`Q` agree to ~1e-9 (Q ~1e-13) and the written `DTRMCloud` files and the
logged ray counts are identical. The control scales the absorptivity by
0.1% (the liquid's absorption coefficient in the two-phase setups).

movingBox runs the overBuoyantPimpleDyMFoam tutorial (a box oscillating
through a background mesh, laminar air heated from the box) for 10 fixed
steps of 2 ms with every solver to 1e-12: identical cell types, U, phi,
rhoUf and dpdt to ~5e-8, T and p to ~1e-10; its control scales the
Sutherland coefficient by 0.1%. movingBoxKEpsilon runs the same with the
tutorial's kEpsilon model switched on (k, epsilon, nut, alphat to ~3e-8,
U ~1e-7); movingBoxKOmegaSST (omega from the tutorial's epsilon, meshWave
wall distance) and movingBoxRealizableKE do the same for those models
(~1e-8). Run with the tutorial's adjustable time
step for 20 steps the time steps agree to ~1e-9 and U to 3e-7.
TJunctionHeat runs the rhoPimpleFoam/RAS/TJunction tutorial (kEpsilon,
totalPressure inlet ramp, viscous dissipation) with its
`outletMappedUniformInletHeatAddition` inlet for 40 steps of 0.25 ms: all
fields agree to ~1e-11 and the inlet temperature (304.07 K at the end) to
1e-14; its control scales Q by 0.1%. h, k and epsilon use upwind there:
limitedLinear on their nearly uniform fields amplifies round-off.
hotRoomWallHeatTransfer is hotRoomCompressible with a `wallHeatTransfer`
ceiling (Tinf 280 K, alphaWall 5): all fields agree to ~2e-8 of their
largest value; its control scales alphaWall by 0.1% (the liquid's absorption coefficient in the two-phase setups).

`tests/heatTransfer/thermo_validation.sh <build-dir>` runs thermoFoam in
both codes on the flow of buoyantSimpleFoam's hotRadiationRoom (coarsened,
40 iterations) with the heater raised to 600 K: SIMPLE with kEpsilon and P1
radiation, PIMPLE with `h` and with `e`, no turbulenceProperties (no
diffusion) and a `semiImplicitSource` on `h`. T agrees to ~1e-13 (gate
1e-8) and the frozen U, phi and alphat are identical; each control raises
the heater to 600.6 K (the no-diffusion case changes the `h` relaxation
factor instead).

`tests/heatTransfer/solar_validation.sh <build-dir>` compares the solar
fluxes `qr` and `qprimaryRad_<band>` on every patch (gate 1e-9; they agree
to ~1e-14): the simpleCarSolarPanel tutorial with and without reflected
rays (`qreflective_<band>` compared too) and as shipped (its
`prghTotalPressure` roof, U, p_rgh and T agree to ~6e-10 once the Debian
v1912 build's reconstruct aliasing is reproduced with
`VELA_EMULATE_V1912_ALIASING=tensor`), the
tutorial's block mesh with three corners moved (warped faces) under sun
tracking over 800 s and under the theoretical-maximum load, a fin whose
shadow edge sits within the rays' start distance, and a block topped by
one warped quad. Each control scales every absorptivity by 0.1% (the liquid's absorption coefficient in the two-phase setups).

The compressible solvers solve for p_rgh around 1e5 Pa, so a converged
pressure solve is only defined to ~1e-9 Pa (VelaCFD's DIC is a multicolour
variant, so its iterates differ from OpenFOAM's at that level), which moves
U by ~1e-8 per step; the h equation (h ~ 3e5 J/kg) amplifies flux
differences of the same size. Their cases therefore run a few steps, and
buoyantCavity starts from OpenFOAM's iteration 20: from rest, its first
fluxes are pure round-off.

| case | settings | max rel. difference |
|---|---|---|
| hotRoomSimple | buoyantBoussinesqSimpleFoam hotRoom, kEpsilon, Jayatilleke walls, 20 iterations | ~1e-12 |
| hotRoomPimple | buoyantBoussinesqPimpleFoam hotRoom, PISO with 2 correctors, 20 steps | ~7e-10 |
| hotRoomPimpleOuter | the same with the momentum predictor, 2 outer correctors, relaxation | ~1e-10 |
| hotRoomPimpleRefined | hotRoomPimple with the cells around the heater refined 2:1 (non-orthogonal faces up to 25 degrees, corrected schemes) | ~2e-10 |
| BenardCells | buoyantBoussinesqPimpleFoam BenardCells, laminar, 40 steps | ~2e-10 |
| iglooWithFridges | buoyantBoussinesqSimpleFoam iglooWithFridges (snappyHexMesh, kEpsilon), 3 iterations with the Debian v1912 reconstruct aliasing reproduced (`VELA_EMULATE_V1912_ALIASING=tensor`; that build diverges on this case, Vela without the emulation does not) | ~3e-11 |
| buoyantCavity | buoyantSimpleFoam buoyantCavity (10x40x4 cells), kOmegaSST, closed volume, iterations 21-25 | ~4e-7 |
| hotRoomCompressible | buoyantPimpleFoam hotRoom (10x5x10 cells), kEpsilon, p level from the mass, 10 steps | ~2e-8 |
| hotRoomCompressibleOuter | the same with 2 outer correctors and relaxation | ~4e-7 |
| hotRoomCompressibleCN | hotRoomCompressible with `CrankNicolson 0.9` | ~3e-9 |
| hotRoomBuoyantKEpsilon | hotRoomCompressible with buoyantKEpsilon (max k 0.37 against 0.026 with kEpsilon) | ~7e-9 |
| hotRoomCompressibleRefined | hotRoomCompressible with the cells around the heater refined 2:1 (non-orthogonal, corrected schemes) | ~1e-8 |

`constrainPressure` sets only the `fixedFluxPressure` gradient: as in
OpenFOAM, the patch values stay as the previous pressure solve left them
until the next solve evaluates the patch, and those stale values enter
`grad(p_rgh)` in the laplacian's non-orthogonal correction. On the refined
hotRoomCompressible, re-evaluating them (as VelaCFD did before) changes U
by 6e-3 of its maximum after 10 steps.

`test_buoyant` (ctest, also run by the GPU workflow) checks a still fluid at
the reference temperature (hydrostatic `p`), a heated square cavity (the
convection cell, bounded T, bit-for-bit repeatability) and the steady
solver on the same cavity; then the same for air with the compressible
solvers (hydrostatic settling, the heated cavity with bit-for-bit
repeatability, the steady solver's mass in the closed cavity).
