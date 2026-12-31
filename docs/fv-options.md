# fvOptions and MRF

VelaCFD's incompressible solvers (`simpleFoam`, `pimpleFoam`, `pisoFoam`
cases) and compressible solvers (`rhoSimpleFoam`, `rhoPimpleFoam` cases) read finite-volume options from `constant/fvOptions` (or
`system/fvOptions` when the constant file is absent) and rotating zones from
`constant/MRFProperties`, in the OpenFOAM v1912 (openfoam.com) form. Every
option and MRF are validated against OpenFOAM v1912 by
`tests/fvOptions/openfoam_validation.sh`, which runs in CI; the fields agree
to about 1e-11 of their largest value (porosity: 5e-10).

## Where options act

As OpenFOAM, for the momentum equation and the k, epsilon and omega
equations of the RAS models:

1. sources are added to the equation (`== fvOptions(psi)`) before it is
   under-relaxed,
2. constraints are applied to the relaxed equation,
3. corrections are applied to the solved field (for `U`: after the momentum
   predictor and after each pressure correction). After a `meanVelocityForce`
   correction the velocity boundary values are re-evaluated, as OpenFOAM
   does.

In the compressible solvers the options also act on the energy equation
(`h` or `e`: sources before relaxation, constraints after, corrections after
the solve and before the thermophysical update) and take their
density-weighted forms, as `fvOptions(rho, psi)` in OpenFOAM v1912:

- `actuationDiskSource`, `radialActuationDiskSource`: times the density of
  the upstream cell;
- `buoyancyForce`, `acousticDampingSource`, `tabulatedAccelerationSource`,
  `rotorDisk` (dynamic pressure): times the cell density;
- `directionalPressureGradientExplicitSource`: the DarcyForchheimer drop with
  the laminar viscosity field and the density;
- `explicitPorositySource`: DarcyForchheimer `mu*D + rho*|U|*F` with the
  laminar viscosity field, powerLaw `rho*C0*|U|^(C1-1)`, fixedCoeff
  `rhoRef*(alpha + beta*|U|)`, solidification `alpha*rho*D(T)`;
- semi-implicit sources, constraints, `limitVelocity`,
  `velocityDampingConstraint`, the mean-velocity forces and the coded
  sources are unchanged (OpenFOAM adds them without the density).

Options are not applied to the pressure equation (OpenFOAM does not either).
A `scalarTransport` function object takes the options of its own
`fvOptions` entry (incompressible solvers and interFoam).

## Common keywords

| Keyword | Meaning |
|---|---|
| `type` | option type (below) |
| `active` | `true` by default |
| `selectionMode` | `all`, `cellZone` (`cellZone name`), `cellSet` (`cellSet name`, read from `constant/polyMesh/sets`), `points` (`points ((x y z) ...)`: the cells containing the points), `geometric` (v2012+: `selection { name { action use; source cylinder; ... } ... }`, topoSet cell sources; a moving source (`solidBodyMotionFunction`) is selected again each time step and is supported for semi-implicit sources and fixed-value constraints) |
| `timeStart`, `duration` | the option acts while `timeStart <= t <= timeStart + duration` |
| `<type>Coeffs` | optional sub-dictionary holding the option's keywords (selection included); without it they are read from the entry itself |

## Implemented types

| Type | Field(s) | What it does |
|---|---|---|
| `scalarSemiImplicitSource`, `vectorSemiImplicitSource`, `symmTensorSemiImplicitSource` | keys of `injectionRateSuSp` | `field (Su Sp)`: adds `Su + Sp*psi` (implicit where `Sp > 0`), divided by the selection volume with `volumeMode absolute`, per unit volume with `specific` |
| `scalarFixedValueConstraint`, `vectorFixedValueConstraint`, `symmTensorFixedValueConstraint` | keys of `fieldValues` | fixes the field to the value in the selected cells. The symmTensor forms act on the Reynolds-stress equation `R` (LRR, SSG, DeardorffDiffStress) and the viscoelastic stress `sigma` (Maxwell), whose equations now take fvOptions sources, constraints and corrections as OpenFOAM v1912. The tensor and sphericalTensor forms are not provided: no solver has an equation of those types |
| `meanVelocityForce` | `fields (U)` | uniform pressure gradient along `Ubar` that drives the volume-averaged velocity to `|Ubar|` (`relaxation`, default 1); reads and writes `<time>/uniform/<name>Properties` (`gradient`) and logs `Pressure gradient source: ...`. In OpenFOAM 13 and 14 cases every patch keeps its values until `U` is next evaluated, as in those versions |
| `patchMeanVelocityForce` | `fields (U)` | as `meanVelocityForce`, with the velocity averaged over the faces of `patch` (area-weighted) |
| `limitVelocity` | `U` (keyword `U`) | scales the velocity down to `max` in the selected cells (and on non-fixed boundary faces with `selectionMode all`); OpenFOAM 13 and 14's `limitMag` with `field U` becomes this option (other fields are refused) |
| `velocityDampingConstraint` | `UNames` or `U` | adds `V^(2/3) (|U| - UMax)` to the diagonal where `|U| > UMax`; logs the number of damped cells |
| `explicitPorositySource` | `UNames` / `U` | porosity with `selectionMode cellZone` and `type DarcyForchheimer` (`d`, `f`), `fixedCoeff` (`alpha`, `beta`) or `powerLaw` (`C0`, `C1`) in `<model>Coeffs`, or `solidification`: an isotropic implicit drag `alpha*D(T)` per unit volume (times `rho` in the compressible solvers), with `D` any Function1 of the temperature field `T` (default `T`), `alpha` an optional phase-fraction field (default `none`) and no latent heat, as OpenFOAM v1912; `D` is evaluated on the host once per momentum equation. The same models serve `constant/porosityProperties` (porousSimpleFoam, rhoPorousSimpleFoam, both pressure modes), with an optional `coordinateSystem` (cartesian, `axes` rotation from two of `e1`, `e2`, `e3`); negative resistances become `-value * max component` |
| `actuationDiskSource` | `fields` | thrust `2 A (n.U_up)^2 a (1 - a)`, `a = 1 - Cp/Ct`, along the disk normal `diskDir`, `U_up` the velocity in the cell containing `upstreamPoint`, shared among the disk cells by volume |
| `radialActuationDiskSource` | `fields` | thrust `2 A a (1 - a)` with the radial distribution `coeffs (c0 c1 c2)`: cell share `(V_c/V) (c0 + c1 r^2 + c2 r^4) / (c0 + c1 R^2/2 + c2 R^4/3)`, `r` the distance from the mean of the disk cell centres and `R` its largest value; as in OpenFOAM v1912 the force is `-|U_up| (n_x U_x, n_y U_y, n_z U_z)` times that, `U_up` the upstream velocity |
| `buoyancyForce` | `fields (U)` | adds the gravity of `constant/g` to every cell |
| `directionalPressureGradientExplicitSource` | `fields (U)` | the source of the windshield tutorials: turns the flow arriving through `faceZone` towards `flowDir` and adds a pressure drop along it, `model DarcyForchheimer` (`D`, `I`, `length`: `-(D nu + I |U|/2) |U| length`, compressible `-(D mu + I rho |U|/2) |U| length`), `constant` (`pressureDrop`) or `volumetricFlowRateTable` (`file` of `(rate drop)` rows, `outOfBounds` clamp, error or warn; the rate is the flux through the face zone, divided by the zone's volume-averaged density when compressible). Each zone cell gets `gradP0 + dGradP + drop`; every velocity correction adds `relaxationFactor (R.Uf - U)/rAU` to `dGradP`, `Uf` the area-weighted velocity upstream of the cell's face-zone faces and `R` the rotation of `Uf` onto `flowDir`, as OpenFOAM v1912. The per-cell gradient is written to and read from `<time>/uniform/<name>Properties`. Every zone cell must lie downstream of a face-zone face (OpenFOAM's source is not a number elsewhere); faces on coupled patches are refused |
| `acousticDampingSource` | `UNames (U)`, or `U` (default `U`) | adds `-w f (U - URef)` (`frequency f`, `w` default 20); in the selected cells the rate is blended by a cosine ramp from 0 within `radius1` of `origin` to 1 beyond `radius2`, and every other cell takes the full rate (as OpenFOAM v1912). `URef` names a field loaded by a `readFields` function object |
| `tabulatedAccelerationSource` | `fields (U)` | body force of a frame in solid-body motion, `-(a + dW x r + W x (W x r) + 2 W x U)` with `r` the cell centre (about the global origin), from `timeDataFileName` (rows `(t ((a) (W) (dW)))`, interpolated in time by a Catmull-Rom spline with linearly extrapolated end neighbours, as OpenFOAM v1912, and clamped outside the table); logs `Time = t accelerations: ...`. Refused together with `buoyancyForce` (OpenFOAM then moves gravity, which needs the buoyant solvers) |
| `rotorDisk` | `fields` | blade-element rotor: `nBlades`, `rpm`, `tipEffect`, `inletFlowType` (`local`, `fixed` with `inletVelocity`, `surfaceNormal` with `inletNormalVelocity`), `geometryMode` (`specified`: `origin`, `axis`, `refDirection`; `auto`: from the zone, oriented by `pointAbove`), `flapCoeffs`, `trimModel fixedTrim`, blade sections `blade { data ((profile (radius twist chord)) ...) }`, profiles `lookup` (`data ((AOA Cd Cl) ...)`, degrees) and `series` (`CdCoeffs`, `ClCoeffs`); writes the force per unit volume as `<name>:rotorForce` and logs the angle-of-attack range and effective drag and lift |
| `limitTemperature` | the energy (`h` or `e`) | compressible solvers: after the energy solve, clips the energy in the selected cells to the values of temperatures `min` and `max` (with `selectionMode all` also on the boundary faces of non-coupled patches) |
| `fixedTemperatureConstraint` | the energy | compressible solvers: fixes the energy to that of a temperature, `mode uniform` (`temperature`, a Function1 of time) or `mode lookup` (the field named by `T`, default `T`) |
| `buoyancyEnergy` | `fields` (the energy) | compressible solvers: adds the work of gravity `rho U.g` (`g` from `constant/g`, velocity `U`) |
| `solidificationMeltingSource` | `U` and the energy | compressible solvers (`thermoMode thermo`): melting and solidification of a pure substance. Once per time step the liquid fraction `<name>:alpha1` (read if present, else 0; written) becomes `alpha1 + relax Cp (T - Tmelt)/L` clipped to [0, 1] in the selected cells; the energy equation loses `L ddt(rho, alpha1)` (none in a run's first step, as OpenFOAM v1912, whose old level of alpha1 is the updated one there), the momentum equation gets the sink `Cu (1 - alpha1)^2/(alpha1^3 + q)` and the Boussinesq force `-rhoRef g beta (T - Tmelt)` (`g` from the case's `constant/g`). `thermoMode lookup` (incompressible) is refused |
| `VoFSolidificationMeltingSource` | `U` and `T` | compressibleInterFilmFoam only (as in OpenFOAM v1912): solidification of the first phase. Once per time step the solid fraction `alpha.<phase1>.solid` (read if present, else 0; written) becomes `min(relax alpha1 alphaSolidT(T) + (1 - relax) alphaSolid, alpha1)` in the selected cells (`alphaSolidT` a Function1 of T); the temperature equation gets `L/Cp1 ddt(rho, alphaSolid)` (none in a run's first step, as OpenFOAM v1912), the momentum equation the sink `Cu alphaSolid^2/((1 - alphaSolid)^3 + q)` |
| `effectivenessHeatExchangerSource` | the energy | compressible solvers: heat exchanged with a secondary flow, `Qt = e(|sum phi|, secondaryMassFlowRate) Cp_mean |sum phi| (secondaryInletT - T_primary)`, with the effectiveness `e` from an `interpolation2DTable` file (`file`, `outOfBounds` error/warn/clamp; warn clamps). `sum phi` is the mass flux through `faceZone` (faces signed by its flipMap; internal faces and non-coupled patch faces, empty faces skipped); `Cp_mean` and `T_primary` (unless `primaryInletT` is given) are `|phi|`-weighted means of the linearly interpolated Cp and T on those faces. `Qt` is spread over the selected cells with the weights `V |U| dT`, `dT` the distance of T below the cells' maximum (heating) or above their minimum (cooling). With `targetQdot`, `secondaryInletT += targetQdotRelax (targetQdot - Qt)/alpha` at every evaluation in time steps whose index is a multiple of `targetQdotCalcInterval` (default 5; relax 0.5); not written, so a restart starts from the dictionary value, as OpenFOAM v1912. Face zones on coupled patches are refused |
| `radiation` | the energy | reactingFoam and rhoReactingFoam (not the buoyant variant; validated in reactingFoam): the radiation model of `constant/radiationProperties` (P1, fvDOM, ... as in [heat-transfer.md](heat-transfer.md)), solved on the first outer iteration and every `solverFreq` steps when the energy equation asks for its source, then `Sh` added to the energy equation, as OpenFOAM v1912's SandiaD_LTS tutorial. The `qr`, `G` and `a` fields are written; the heat release `Qdot` feeds the emission of `greyMeanAbsorptionEmission`. Other solvers refuse the option |
| `viscousDissipation` | `fields` (default: the energy) | compressible solvers: viscous heating `-(devRhoReff && grad(U))` = `(mu + rho nut) dev(twoSymm(grad(U))) && grad(U)`, `grad(U)` with the `grad(U)` scheme (velocity `U`) |
| `scalarCodedSource`, `vectorCodedSource` | `fields` | C++ in `codeAddSup`, `codeSetValue` (or `codeConstrain`) and `codeCorrect`, compiled at run time ([coded.md](coded.md)) |

Not supported yet (named refusals, exit code 2): other option types,
`rotorDisk` with `trimModel targetCoeffTrim` or data read from files,
coordinate systems other than cartesian with `axes` (or `none`) rotation, MRF or
rotor disks next to coupled patches, actuation and rotor disks in decomposed runs. OpenFOAM.org `fvModels`/`fvConstraints`
are translated for the types listed in [openfoam-versions.md](openfoam-versions.md); other types are refused with
`unsupported [fvModels]`.

## MRF

`constant/MRFProperties` lists zones:

```
MRF1
{
    cellZone    rotor;
    active      yes;
    nonRotatingPatches ();   // or excludedPatches; names or regular expressions
    origin      (0 0 0);
    axis        (0 0 1);
    omega       104.72;      // rad/s; any Function1 of time (table, ...)
}
```

With `Omega = omega(t) * axis/|axis|`:

- the momentum equation of the absolute velocity gets `Omega x U` in the
  zone cells;
- the face flux is relative to the rotating frame:
  `phi -= (Omega x (Cf - origin)) . Sf` on every internal face with a zone
  cell on either side and on boundary faces of zone cells on
  `nonRotatingPatches`; boundary faces of zone cells on other patches are
  rotating walls (flux 0, velocity `Omega x (Cf - origin)`); faces of
  cyclic and processor patches with a zone cell on either side get the
  relative flux like internal faces;
- a `cyclicAMI` (or `cyclicACMI`, `cyclicPeriodicAMI`) rotating interface
  follows OpenFOAM v1912 and v2412, which do not count AMI patches as
  coupled: its faces on the zone side are rotating-wall faces (relative
  flux 0) unless `nonRotatingPatches` lists the AMI patches, which then get
  the relative flux; faces on the other side keep the absolute flux. The
  default leaves the zone's flux unbalanced by whatever crosses the
  interface (OpenFOAM's usual advice is to list the AMI patches), and the
  log says how many AMI faces were taken as rotating walls. Other coupled
  patch types in a case with MRF zones, and AMI patches in OpenFOAM 13
  cases, are refused;
- the fixedFluxPressure gradient uses the relative boundary flux;
- in `pimpleFoam` and `rhoPimpleFoam`, the `ddtCorr` flux correction is
  zero on the zone faces.

In `rhoSimpleFoam` and `rhoPimpleFoam` the terms are density-weighted:
`rho Omega x U` in the momentum equation, and the frame flux of the mass
flux is multiplied by the interpolated face density
(`MRF.makeRelative(fvc::interpolate(rho), phiHbyA)`).

`phi` written by the solver is the relative flux, as OpenFOAM.

## GPU notes

Selections are device label lists and every option is a kernel over its
cells; geometry (rotor frames, porosity tensors, MRF face lists) is built on
the host once. Host-waiting reductions: `meanVelocityForce` (2 per
correction), `velocityDampingConstraint` (1 per momentum assembly, for its
log line) and `rotorDisk` (4 per assembly, for its log lines).
