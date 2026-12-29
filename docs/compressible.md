# Compressible solvers: rhoSimpleFoam, rhoPorousSimpleFoam, rhoPimpleFoam, rhoPimpleAdiabaticFoam, sonicFoam, sonicLiquidFoam and rhoCentralFoam

`vela` runs `rhoSimpleFoam` and `rhoPimpleFoam` cases with the pressure-based
compressible solvers `velaRhoSimple` and `velaRhoPimple`. They follow
OpenFOAM v1912's algorithms step by step (the order of every equation,
relaxation and limit), so fields agree with OpenFOAM's to round-off when the
linear solvers are converged tightly. `phi` is the mass flux.

| VelaCFD | OpenFOAM | Algorithm | fvSolution dictionary |
|---|---|---|---|
| `velaRhoSimple` | `rhoSimpleFoam` | steady SIMPLE, SIMPLEC (`consistent yes`), transonic | `SIMPLE` |
| `velaRhoPorousSimple` | `rhoPorousSimpleFoam` | steady SIMPLE with porosity zones, pressure-explicit or pressure-implicit | `SIMPLE` |
| `velaRhoPimple` | `rhoPimpleFoam` | transient PIMPLE / PISO, SIMPLEC, transonic | `PIMPLE` |
| `velaRhoPimpleAdiabatic` | `rhoPimpleAdiabaticFoam` | transient PIMPLE, isentropic temperature (low Mach number aeroacoustics) | `PIMPLE` |
| `velaSonic` | `sonicFoam` | transient PIMPLE, transonic pressure equation, internal energy | `PIMPLE` |
| `velaSonicLiquid` | `sonicLiquidFoam` | transient PIMPLE, liquid of constant compressibility, laminar | `PIMPLE` |
| `velaRhoCentral` | `rhoCentralFoam` | density-based, explicit central schemes (Kurganov, Tadmor) | none |

For steady transonic external flow (an aerofoil at Mach 0.73), see
[Transonic aerofoil validation](transonic-validation.md): the settings that
work, and how robust and accurate the pressure-based solvers are there.

```bash
vela -case path/to/squareBend      # application rhoSimpleFoam
velaRhoPimple -case path/to/cavity # direct entry point, same options
```

`totalPressure` on the pressure takes OpenFOAM's compressible forms:
`p0 - 0.5 rho |U|^2` by default, `p0/(1 + 0.5 psi |U|^2)` with `psi
thermo:psi`, and the isentropic form with `gamma` above 1;
`uniformTotalPressure` likewise, with `p0` a Function1 of time.
`totalTemperature` gives `T0/(1 + 0.5 psi (gamma-1)/gamma |U|^2)` on
inflow faces and `T0` on outflow faces. The non-reflecting outflow
conditions `advective` and `waveTransmissive` (any field, usually p) advect
the field out with the wave speed `phi/|Sf|` (divided by the face density
for a mass flux), plus the speed of sound `sqrt(gamma/psi)` for
`waveTransmissive`, using the field's ddt scheme (Euler, CrankNicolson,
backward or localEuler) and the boundary values of the last time steps;
with `lInf` the value relaxes towards `fieldInf` over that length.

For rarefied gas at walls (rhoCentralFoam's own conditions):
`maxwellSlipU` is a partial slip, U = vf Uref + (1 - vf)(I - nn).U_P with
vf = 1/(1 + deltaCoeffs C1 mu/rho) and C1 = sqrt(psi pi/2)(2 - sigma)/sigma
(`accommodationCoeff` sigma), and Uref = `Uwall` minus the thermal-creep
term 3 nu/(4 T) (I - nn).grad(T) (`thermalCreep`, default on) and the
curvature term C1/rho (I - nn).(n.tauMC) (`curvature`, default on);
`smoluchowskiJumpT` is the matching temperature jump, mixed towards `Twall`
with vf = 1/(1 + deltaCoeffs C2), C2 = mu/rho sqrt(psi pi/2) 2 gamma/(Pr
(gamma + 1)) (2 - sigma)/sigma, where Pr is read from
`mixture/transport/Pr` of thermophysicalProperties (even with Sutherland
transport, which has no other use for it) and `gamma` defaults to 1.4.
`partialSlip` (vectors, `valueFraction`, optional `refValue`) is the
general blend of a fixed value and slip.

Flow can be laminar, RAS (`kEpsilon`, `RNGkEpsilon`, `realizableKE`,
`LaunderSharmaKE`, `buoyantKEpsilon`, `v2f`, `kEpsilonPhitF`, `kOmega`, `kOmegaSST`,
`kOmegaSSTSAS`, `kOmegaSSTLM`, `SpalartAllmaras` and the Reynolds-stress
`LRR` and `SSG`) or LES (`Smagorinsky`, `WALE`, `kEqn`, `dynamicKEqn`,
`dynamicLagrangian` and the Spalart-Allmaras and k-omega SST DES, DDES and
IDDES variants): every model of OpenFOAM v1912's compressible turbulence
library except DeardorffDiffStress, which v1912 lists but which stops there
with incompatible dimensions in its R equation (Vela refuses it). The
models run in OpenFOAM's
compressible forms: density-weighted transport equations, `nu = mu/rho`,
`div(phi/interpolate(rho))` in the compressibility terms) with their wall
functions (`nutkWallFunction`, `epsilonWallFunction`, `omegaWallFunction`,
`kqRWallFunction`, ...). The Reynolds-stress models bring their own
momentum stress, OpenFOAM's `divDevRhoReff`: `laplacian(rho nut, U) +
div((rho*R)) - div((rho nu) dev2(T(grad(U)))) - laplacian(rho nuEff, U)`
(divSchemes `div((rho*R))` and
`div(((rho*(thermo:mu|rho))*dev2(T(grad(U)))))`, both `Gauss linear`).
rhoCentralFoam refuses Reynolds-stress models. The turbulent thermal diffusivity `alphat = rho
nut/Prt` (`Prt` from the model coefficients, default 1) is read from
`0/alphat` with `compressible::alphatWallFunction` (its own `Prt`, default
0.85), `compressible::alphatJayatillekeWallFunction` (thermal law of the
wall; `Prt` 0.85, `kappa` 0.41, `E` 9.8; y+ from the nut wall function, the
heat flux lagged on the previous wall alphat, as OpenFOAM v1912) or
`calculated` patches, and enters the energy equation through
`alphaEff = CpByCpv (alpha + alphat)`.

Compressible cases need a double-precision build (the default): in single
precision, pressure corrections are below the resolution of an absolute
pressure of 1e5 Pa and the pressure solver stalls.

## Thermophysical models

`constant/thermophysicalProperties`, `thermoType`:

| Entry | Supported |
|---|---|
| `type` | `hePsiThermo`, `heRhoThermo` |
| `mixture` | `pureMixture` (multi-species mixtures: `reactingFoam`, see [combustion.md](combustion.md)) |
| `transport` | `const` (`mu`, `Pr`), `sutherland` (`As`, `Ts`), `polynomial` (`muCoeffs<8>`, `kappaCoeffs<8>`), `WLF` (`mu0`, `Tr`, `C1`, `C2`, `Pr`: `mu = mu0 exp(-C1 (T - Tr)/(C2 + T - Tr))`; v1912 builds it only with `eConst`, `rhoConst` and `e` in `heRhoThermo`) |
| `thermo` | `hConst` (`Cp`, `Hf`), `eConst` (`Cv`, `Hf`), `janaf` (`Tlow`, `Thigh`, `Tcommon`, `lowCpCoeffs`, `highCpCoeffs`; molar coefficients, temperatures clamped to [Tlow, Thigh] in the temperature iteration), `hPolynomial` (`CpCoeffs<8>`, `Hf`; the sensible enthalpy is the integral of Cp from 298.15 K; on OpenFOAM v2412 cases (`Tref`, `Href`) the absolute enthalpy is `Href` at `Tref`, so it leaves out `Hf`, as v2412 does) |
| `equationOfState` | `perfectGas`; with `heRhoThermo` also `rhoConst` (`rho`), `incompressiblePerfectGas` (`pRef`), `perfectFluid` (`R`, `rho0`), `rPolynomial` (`C`, five coefficients), `icoPolynomial` (`rhoCoeffs<8>`, rho a polynomial in T), `Boussinesq` (`rho0`, `T0`, `beta`: `rho0 (1 - beta (T - T0))`) and `adiabaticPerfectFluid` (`p0`, `rho0`, `gamma`, `B`: `rho0 ((p + B)/(p0 + B))^(1/gamma)`); `PengRobinsonGas` (`Tc`, `Vc`, `Pc`, `omega`) in both: the compressibility Z from the cubic and its departure functions added to H, Cp and Cp - Cv, in the combinations v1912 builds |
| `specie` | `specie` (`molWeight`) |
| `energy` | `sensibleEnthalpy` (`h`), `sensibleInternalEnergy` (`e`) |

Anything else (tabulated properties, liquidProperties,
other equations of state, mixtures) is refused with the name of the entry. The
gas constant is OpenFOAM's (RR = 1000 NA k with its `controlDict`
constants). Temperature follows from the energy by OpenFOAM's Newton
iteration (relative tolerance 1e-4), on every cell and boundary face, in a
kernel. `dpdt` (default yes) adds dp/dt to the enthalpy equation; the field is written with the others and read on a restart, as OpenFOAM does.

The energy field takes its boundary conditions from `T` as OpenFOAM does:
fixed-value `T` patches give a fixed energy, `zeroGradient` and
`fixedGradient` a gradient energy condition, mixed-type patches
(`inletOutlet`, ...) a mixed energy condition.

## Algorithm

`rhoSimpleFoam`: momentum predictor with `divDevRhoReff`, energy equation,
pressure corrector (`pEqn` or the SIMPLEC `pcEqn`), with the transonic
form (`transonic yes`, `div(phid,p)`), the closed-domain mass correction,
`pressureControl` (`pMin`/`pMax`, `pMinFactor`/`pMaxFactor`, or the older
`rhoMin`/`rhoMax`), and field relaxation of `p` and `rho`.

`rhoPimpleFoam`: continuity (`rhoEqn`) at the first outer corrector,
momentum with `ddt(rho,U)`, energy with the kinetic energy terms, pressure
corrector with `psi*ddt(p)`, the compressible `ddtCorr`, the transonic
form, `pressureControl` and `rhoMin`/`rhoMax`, `SIMPLErho`, `nOuterCorrectors`,
`nCorrectors`, `consistent`, the Euler, backward and `CrankNicolson <ocCoeff>`
time schemes, fixed and adjustable time steps (compressible Courant number),
and local time stepping (`ddtSchemes { default localEuler; }`, see below).
fvOptions and MRF
zones are supported with their density-weighted forms
([fv-options.md](fv-options.md)).

### Time schemes

Each term uses its own `ddtSchemes` entry (`ddt(rho,U)`, `ddt(rho)`,
`ddt(p)`, `ddt(rho,h)` or `ddt(rho,e)`, `ddt(rho,K)`, `ddt(rho,k)` and the
other model fields), falling back to `default`.

`CrankNicolson <ocCoeff>` follows OpenFOAM v1912's `CrankNicolsonDdtScheme`,
including its time-index behaviour: each term keeps a `ddt0` field from its
first use, and from the next step on that field is advanced at every use of
the term (so a term used several times per step, such as `ddt(rho)` in
the continuity and pressure equations, advances it several times), as
OpenFOAM does. `ddt0(p)` starts one step earlier because OpenFOAM's
`createDpdt.H` evaluates `fvc::ddt(p)` before the time loop. The ddt0
fields are not written, and a restart starts the scheme again with an
Euler step (OpenFOAM reads its stored ddt0 fields); VelaCFD prints a
notice when a Crank-Nicolson case is restarted. `ocCoeff` must be a number
(not a Function1 dictionary).

Local time stepping (`default localEuler`; every ddt entry must then be
`localEuler`) is rhoPimpleFoam's `setRDeltaT.H`: the reciprocal time step
of each cell from `maxCo` (and, transonic, the psi flux), limited by
`maxDeltaT`, smoothed with `rDeltaTSmoothingCoeff` and damped with
`rDeltaTDampingCoeff`. The field `rDeltaT` is written with the results and
read on a restart. Cyclic patches and decomposed runs (processor,
processorCyclic) are supported: the smoothing wave crosses them in
OpenFOAM's order, and the damping also applies to the boundary values (as
v1912's whole-field `max`). cyclicAMI, cyclicACMI and cyclicPeriodicAMI
patches too, as v1912's FaceCellWave (an AMI face starts unchanged; an
uncovered ACMI face receives nothing), also with an AMI pair split between
processors. Gated decomposed
(`tests/parallel/parallel_validation.sh`: ductLTS on 2 and 4 ranks,
forwardStepLTS for rhoCentralFoam on 4, cavityAMILTS cut at and along its
AMI, ~1e-9..1e-11 against OpenFOAM's decomposed runs).

### Moving meshes

rhoPimpleFoam cases with a `dynamicMotionSolverFvMesh` (solidBody, the
Laplacian motion solvers, `sixDoFRigidBodyMotion` or `rigidBodyMotion`, as pimpleFoam;
see [solvers.md](solvers.md)) follow OpenFOAM v1912's rhoPimpleFoam:

- the face momentum `rhoUf` (read from the start time if present, else
  `interpolate(rho*U)`) replaces the old flux in `ddtCorr` (`Sf & rhoUf.oldTime()`
  with the moved face areas) and is corrected after each pressure
  corrector (`fvc::correctRhoUf`); it is written with `meshPhi`;
- with `correctPhi` (the default) the mass flux after the move is
  `Sf & rhoUf`, corrected by `ddt(psi, pcorr) + div(phi) - laplacian(1, pcorr)
  = divrhoU`, where `divrhoU` is the divergence of the absolute flux on the
  mesh before the move, then made relative (`phi -= interpolate(rho)*meshPhi`);
- the old values of `ddt(rho)`, `ddt(rho,U)`, `ddt(rho,he)`, `ddt(rho,K)` and
  `ddt(p)` fill the old cell volumes; `div(phiv,p)` (internal energy) uses
  the absolute volume flux, and `dpdt` (enthalpy) subtracts
  `div(meshPhi,p)`;
- the turbulence models' `divU` uses the absolute volume flux, and the
  wall distances follow the mesh; `moveMeshOuterCorrectors` and
  `checkMeshCourantNo` are read.

`CrankNicolson <ocCoeff>` works on these moving meshes too (not with
adaptive refinement). As in v1912, every term's `ddt0` field is advanced
with the old and old-old cell volumes (`V00` starts as a copy of `V0` when
the scheme is first built on the moving mesh); the mesh flux of
`fvc::meshPhi(rho, U)` (the relative flux, `divrhoU`, `correctRhoUf`,
`dpdt`) and of the movingWallVelocity walls is off-centred through one
shared `meshPhiCN_0`, advanced at every one of those uses; the flux
correction keeps the face momentum's own time derivative
(`ddtCorrDdt0(rhoUf)`); and `ddt(psi,pcorr)` takes the coefficient
`1 + ocCoeff` after its first step. `ddt(rho,U)` and `ddt(U)` must then be
the same scheme (they share the mesh-flux state). `divrhoU` is evaluated
before the time is incremented, so its mesh flux is that of the previous
step's time index.

## Not yet supported

Refused by name until implemented: local time stepping in decomposed runs
or with coupled patches (`localEulerCoupled`). On moving meshes: other
than Euler time schemes (CrankNicolson in rhoPimpleFoam without refinement
is supported), local time stepping, the transonic pressure
equation and `compressible::alphatJayatillekeWallFunction`;
rhoSimpleFoam and the buoyant solvers refuse moving meshes.

## Validation

`tests/compressible/openfoam_validation.sh` runs 45 cases with OpenFOAM
v1912 and with `vela -strict` and compares U, p, T, rho and phi (maximum
difference at most 1e-6 of the largest value; in practice about 1e-8;
the turbulent cases also compare the model's fields, nut and alphat):

| Case | Solver | Covers |
|---|---|---|
| cavity (laminar) | rhoPimpleFoam | hePsiThermo, const, hConst, h, PISO, pMin/pMax |
| cavityE | rhoPimpleFoam | eConst, e, 3 outer correctors, SIMPLEC |
| sineWave | rhoPimpleFoam | backward, Sutherland, rhoMax, sine inlet pressure |
| sineWaveTransonic | rhoPimpleFoam | heRhoThermo, transonic pressure equation |
| TJunctionMachNumber (to t = 0.05) | rhoPimpleFoam | the RAS TJunction (kEpsilon, uniformTotalPressure inlet, adjustable step) with `outletMachNumberPressure` outlets: one choked (M 0.05, relax 0.1), one from pBack/A1/c1; linearUpwind U, upwind k/epsilon/h |
| sineWaveDamping (to t = 0.01) | rhoPimpleFoam | the full tutorial: `waveTransmissive` outlet (backward, lInf), `acousticDampingSource` towards the `fieldAverage` mean UMean (also compared) |
| squareBend (coarse, laminar) | rhoSimpleFoam | heRhoThermo, Sutherland, e, transonic, SIMPLEC |
| squareBendH | rhoSimpleFoam | hePsiThermo, h, SIMPLE, p and rho relaxation |
| squareBendTotalPressureRho, -Psi | rhoSimpleFoam | `totalPressure` inlet, p0 - 0.5 rho U^2 and the psi form with gamma 1.4 |
| squareBendUniformTotalPressure | rhoSimpleFoam | `uniformTotalPressure` with a table p0(t), psi form |
| squareBendMassFlowRate, -Extrapolated | rhoSimpleFoam | `flowRateInletVelocity` with `massFlowRate` and the density field (uniform and extrapolated profile) |
| squareBendRhoConst, -IncompressiblePerfectGas | rhoSimpleFoam | equations of state without compressibility (water at 1 m/s) |
| squareBendKEpsilon | rhoSimpleFoam | k-epsilon, wall functions, alphatWallFunction |
| cavityKOmegaSST | rhoPimpleFoam | k-omega SST, omegaWallFunction, alphat (tutorial schemes, limitedLinear for k and omega) |
| cavityCrankNicolson | rhoPimpleFoam | `CrankNicolson 0.9` with k-omega SST (all terms, dpdt, ddtCorr, model equations) |
| cavityECrankNicolson | rhoPimpleFoam | `CrankNicolson 0.7`, e, 3 outer correctors, SIMPLEC |
| ductLTS | rhoPimpleFoam | angledDuctLTS: `localEuler`, k-epsilon, explicit porosity, 20 iterations; also compares rDeltaT |
| ductLTSTransonic | rhoPimpleFoam | the same with the transonic formulation, rDeltaT damping and maxDeltaT |
| cavityAMILTS | rhoPimpleFoam | the laminar cavity in two blocks joined by a non-conformal cyclicAMI pair, `localEuler` with rDeltaT smoothing across it; also compares rDeltaT |
| channelACMILTS | rhoPimpleFoam | a laminar air channel on the oscillatingInletACMI2D mesh (static), `localEuler` with rDeltaT smoothing across its cyclicACMI pair (uncovered faces receive nothing); also compares rDeltaT |
| channelPeriodicAMILTS | rhoPimpleFoam | the same on the oscillatingInletPeriodicAMI2D mesh moved to t = 0.1 (rotational cyclicPeriodicAMI, static) |
| cavityJayatilleke | rhoPimpleFoam | `compressible::alphatJayatillekeWallFunction` on heated and cooled walls (30 m/s lid, y+ 4..15), nutUSpaldingWallFunction lid |
| squareBendRNGkEpsilon, -realizableKE, -LaunderSharmaKE | rhoSimpleFoam | the other k-epsilon models; mixing-length inlet with the model's Cmu |
| squareBendV2f, squareBendKEpsilonPhitF | rhoSimpleFoam | elliptic-relaxation models, from a k-epsilon start |
| cavityKOmega, -KOmegaSSTSAS, -KOmegaSSTLM, -SpalartAllmaras | rhoPimpleFoam | the other RAS models |
| cavityLRR, cavitySSG | rhoPimpleFoam | Reynolds-stress models from R = 2/3 k I (LRR with wall reflection) |
| cavitySmagorinsky, -WALE, -kEqn | rhoPimpleFoam | LES, cubeRootVol delta |
| cavitydynamicKEqn, cavitydynamicLagrangian | rhoPimpleFoam | dynamic LES models, simple test filter |
| cavity{SpalartAllmaras,kOmegaSST}{DES,DDES,IDDES} | rhoPimpleFoam | DES variants (IDDESDelta for IDDES) |
| cavityStretched | rhoPimpleFoam | moving mesh: displacementLaplacian, the right wall recedes (the gas expands), movingWallVelocity, h with dpdt; also meshPhi and rhoUf (~2e-9) |
| cavityStretchedMRF | rhoPimpleFoam | cavityStretched with an MRF zone (20 rad/s) over its middle cells (~2e-9, as cavityStretched) |
| cavityEStretched, -Outer | rhoPimpleFoam | the same with e, 3 outer correctors, SIMPLEC; -Outer moves at every outer corrector (~1e-6: round-off is amplified, a 1e-10 change of mu moves the result as much) |
| cavityStretchedNoCorrectPhi | rhoPimpleFoam | `correctPhi no` |
| cavityKOmegaSSTStretched | rhoPimpleFoam | k-omega SST on the deforming mesh (upwind k and omega: their uniform start gives round-off gradients that switch TVD limiters) |
| cavityRotating | rhoPimpleFoam | solidBody rotatingMotion of the whole cavity (PBiCGStab for U and h) |
| cavityFastWall | rhoPimpleFoam | the right wall recedes at 10 m/s (dt 2.5e-5, correctPhi); h convected linearly, since h is uniform to round-off after the first step and a TVD limiter would be picked by round-off (~1e-11) |
| boxFastWall, -Restart | rhoPimpleFoam | a 70 x 35 mm box of 1 mm cells, symmetry planes, a wall receding at 10 m/s, 2 outer correctors; -Restart continues from a written time, reading dpdt (~2e-11) |
| cavityStretchedCN, cavityEStretchedCN | rhoPimpleFoam | `CrankNicolson 0.9` on the deforming cavity, the right wall accelerating; h and e (~4e-9; without the off-centred mesh flux the results move by 6%) |
| cavityKOmegaSSTStretchedCN | rhoPimpleFoam | cavityKOmegaSSTStretched with `CrankNicolson 0.9` and the accelerating wall (~1e-8) |
| boxFastWallCN | rhoPimpleFoam | boxFastWall with `CrankNicolson 0.9`, the wall accelerating to 15 m/s (~1e-9) |
| sixDoFRho, rigidBodyRho | rhoPimpleFoam | a light body (0.5 kg) on a spring in air on the floatingObject mesh, moved by sixDoFRigidBodyMotion (Newmark, line and axis constraints) or rigidBodyMotion (symplectic, Pa/Ra/Rz joints); fields and body state (~5e-11) |

Each comparison has a must-fail control (viscosity x 1.001 must fail the
comparison), and a determinism gate runs sineWave twice with binary output
(identical bytes) and once with As changed by one ULP (different bytes).

## overRhoPimpleDyMFoam: overset meshes

`application overRhoPimpleDyMFoam;` runs rhoPimpleFoam on overset meshes
in motion (`src/solvers/over_rho_pimple.cpp`, a `dynamicOversetFvMesh` in
`constant/dynamicMeshDict`), with the stencils (inverseDistance,
cellVolumeWeight) and overset matrix rows of
[overPimpleDyMFoam](solvers.md#overpimpledymfoam-overset-meshes). As
OpenFOAM v1912's solver:

- before the time step, with `correctPhi`, `divrhoU = div(absolute phi)`
  is stored on the old mesh; on the first outer corrector the mesh moves,
  the stencil is rebuilt and every field is interpolated in its
  interpolated cells (divrhoU and dpdt included). Old levels are
  interpolated only where OpenFOAM's hash-ordered field loop visits the
  field before its old level (on twoSimpleRotors `U_0`, `p_0`, `K_0` and
  `h_0` are, `rho_0` is not);
- `rhoUf` keeps its value on faces of the old face mask and takes
  `interpolate(rho U)` elsewhere and on the boundary, `phi = Sf . rhoUf`;
  `correctPhi` solves pcorr with p's overset patches (so with the overset
  rows), then phi is masked by the face mask, U by the cell mask, and phi
  is made relative to the mesh motion;
- `rhoEqn` is a matrix solve with the overset rows (solver `rho`);
- the pressure equation uses an interpolated `1/A`, `HbyA` constrained,
  `ddtCorr` from `rhoUf` weighted by the old face mask,
  `U = cellMask (HbyA - rAU grad p)`, `rhoUf` corrected, dpdt with
  `-div(meshPhi, p)` and `phi *= faceMask` at the end. The Courant number
  sums `|phi|` over the faces of each cell, interpolated in the
  interpolated cells. On a dynamic mesh dpdt is written, and read at a
  restart.

Laminar, kEpsilon and realizableKE flow are validated; other turbulence
models (kOmegaSST: from the tutorial's uniform start OpenFOAM's own result
moves by 1e-2 under a 1e-12 change of the rotation speed), MRF, local time
stepping, the transonic and consistent pressure equations and
`moveMeshOuterCorrectors` are refused by name.

`tests/compressible/overset_validation.sh` runs the twoSimpleRotors
tutorial (cellVolumeWeight, two rotors) for 10 fixed steps, also with
`ddtCorr`, with two outer correctors and with kEpsilon and realizableKE,
and compares U, p,
T, rho, phi, rhoUf, dpdt and cellTypes (and k, epsilon, nut, alphat) (~5e-10 of the largest value; tolerance 1e-8).
div(phi,h) is linear there: h starts uniform, and limitedLinear then
depends on round-off (both codes 5e-8 apart after one step otherwise).
Each comparison has a must-fail control (Cp x 1.001), and a determinism
gate requires identical bytes from two runs and different bytes after a
one-ULP change of Cp.

## overRhoSimpleFoam: steady flow on overset meshes

`application overRhoSimpleFoam;` runs rhoSimpleFoam on overset meshes
(`src/solvers/over_rho_simple.cpp`, a `dynamicOversetFvMesh` in
`constant/dynamicMeshDict`). As OpenFOAM v1912's solver, the mesh is
updated once at the start (the motion solver at the start time, then the
stencil), before any field is read. Each SIMPLE iteration:

- the relaxed momentum equation is solved with `-cellMask grad(p)`;
- rhoSimpleFoam's energy equation, with the overset rows of h;
- the pressure equation uses `1/A` and `H` interpolated in the
  interpolated cells, `rhorAUf = faceMask interpolate(rho rAU)`,
  `HbyA = cellMask rAU H` (constrained), `phiHbyA = interpolate(rho)
  flux(HbyA)`, adjustPhi and, with `oversetAdjustPhi yes` in SIMPLE, the
  fringe flux balance; then p relaxed, `U = HbyA - rAU cellMask grad(p)`,
  the pressure limits, the closed-volume correction and `rho =
  thermo.rho()` relaxed.

Laminar, kEpsilon and realizableKE flow are validated; other turbulence
models, MRF, the transonic and consistent (SIMPLEC) pressure equations are refused by name.

`tests/compressible/overset_validation.sh` also runs the hotCylinder
tutorial (inverseDistance, kEpsilon, heRhoThermo) for 5 iterations, plus a
laminar, an oversetAdjustPhi and a realizableKE variant, and compares U, p, T, rho, phi,
k, epsilon, nut, alphat and cellTypes (~5e-11; laminar ~2e-8 with
tolerance 1e-7, because the large laminar `rAU` turns the round-off of the
converged absolute pressure into U differences that OpenFOAM's own
tolerance cannot reduce). Two typos of the tutorial are fixed in the copy
(a missing `;` after epsilon's `inletValue`, and `diffusivity uniform 1`).
Must-fail control and determinism as above.

## sonicFoam: trans-sonic and supersonic gas flow

`velaSonic` (or `vela` with `application sonicFoam`) follows OpenFOAM
v1912's sonicFoam: psiThermo (`hePsiThermo`) in internal energy, the
continuity equation solved once at the start of each time step, then the
PIMPLE loop of momentum, energy and nCorrectors pressure correctors in the
transonic form

    ddt(psi, p) + div(phid, p) - laplacian(rho rAU, p) = 0,
    phid = interpolate(psi) (flux(HbyA) + rhorAUf ddtCorr(rho, U, phi)/interpolate(rho)),

followed by the continuity equation, the continuity errors and the velocity
correction. As in OpenFOAM, sonicFoam has no pressure limits,
`fixedFluxPressure` constraint or relaxation of p, keeps the time step fixed
(`adjustTimeStep` is reported as ignored), starts from rho = thermo.rho()
(a `rho` file is not read) and does not write rho. psi's old-time level is
created by its first use in the first pressure equation, after the first
energy equation, as in OpenFOAM.

`application sonicDyMFoam;` runs it on a moving mesh, as OpenFOAM v1912's
sonicDyMFoam: divrhoU is taken on the old mesh, the time step is adjusted
from the Courant number (`adjustTimeStep` is honoured here, with
setInitialDeltaT at the start), the mesh moves once per step before the
continuity equation (the motion solver's non-final settings), with
`correctPhi` (default on) phi comes from `rhoUf` and is corrected by pcorr
(whose `fvm::ddt(psi, pcorr)` creates psi's old level, so in the first step
psi's old level is the initial psi); `phid` is made relative to the motion
(`phid -= interpolate(psi) meshPhi`), `fvm::ddt(psi, p)` takes the old
volumes, `rhoUf` is corrected after every pressure corrector, and rho is
NOT reset to thermo.rho() at the end of the step. rhoUf and meshPhi are
written.

Refused by name until implemented: time schemes other than Euler, MRF
zones, fvOptions on the pressure equation. Laminar, RAS and LES models
work as in rhoPimpleFoam.

`supersonicFreestream` (velocity): a mixed condition for supersonic far
fields that turns the cell velocity by the Prandtl-Meyer angle for the
local pressure (expansion where p >= pInf, compression where p < pInf) from
the freestream `UInf`, `pInf`, `TInf` and `gamma`; outflow faces where the
result is subsonic become zero-gradient. As OpenFOAM, it stops with an
error for a subsonic freestream or a subsonic inflow.

### Validation

`tests/compressible/sonic_validation.sh` runs the sonicFoam tutorials with
OpenFOAM v1912 and `vela -strict`, every linear solver replaced by a tight
PBiCGStab solve, and compares U, p, T and phi (and k, epsilon, nut and
alphat for prism) to 1e-6 of the largest value (in practice 1e-12):

| Case | Covers |
|---|---|
| shockTube (to t = 0.007, 700 steps) | setFields initial state, the tutorial's limitedLinear schemes |
| forwardStep (to t = 0.05) | Mach 3 over a step, nOuterCorrectors 2; e, K and div(phiv,p) with linearUpwind |
| prism (to t = 1e-4, 200 steps) | k-epsilon with wall functions, compressible::alphatWallFunction, `supersonicFreestream` far field, `waveTransmissive` outlet, limitedLinearV |
| movingCone, -NoCorrectPhi (to t = 2e-6, 71 steps) | sonicDyMFoam: the tutorial's cone moving at 160 m/s (velocityComponentLaplacian, movingWallVelocity, wedge), correctPhi on and off, adjusted time step; also rhoUf, meshPhi and cellMotionUx (~4e-9). The air starts uniform, so the tutorial's vanLeer schemes are linearUpwind (with vanLeer both codes are 2e-2 apart after one step) |

Two tutorial settings are changed where a round-off difference from the
linear solvers would switch a discrete decision: forwardStep starts from a
uniform field, where the limitedLinear limiter of e, K and div(phiv,p)
depends on the sign of round-off-sized differences (with the tutorial's
schemes the fields differ by about 1e-7 after the first step), and prism's
far-field walls are parallel to the flow, so their flux is round-off with
a random sign, which flips the inletOutlet conditions of k and epsilon
(zeroGradient in the gate). forwardStep is chaotic after about t = 0.07.
Each comparison has a must-fail control (Cp x 1.001 must fail).

The nacaAirfoil tutorial (k-epsilon on a converted STAR-CD mesh) runs and
agrees to about 1e-8 in U, p and T after 50 steps, but epsilon in the
wake cells behind the trailing edge differs by about 3e-7 from the first
step (the same under rhoPimpleFoam), so it is not in the gate yet.

## rhoPorousSimpleFoam: porous media

`velaRhoPorousSimple` (or `vela` with `application rhoPorousSimpleFoam`)
is rhoSimpleFoam with the porosity zones of `constant/porosityProperties`
(`DarcyForchheimer`, `fixedCoeff` and `powerLaw` on a `cellZone`, with an
optional `coordinateSystem`), as OpenFOAM v1912's rhoPorousSimpleFoam:

- pressure-explicit porosity (`nUCorrectors 0`, the default): after the
  momentum relaxation, the isotropic part of the resistance goes on the
  diagonal and the rest to the source, and the momentum equation is
  solved;
- pressure-implicit porosity (`SIMPLE { nUCorrectors n; }`, n > 0): the
  momentum equation is not solved. With TU = I A + resistance (A, the
  relaxed diagonal) and trTU = inv(TU), U = trTU & (H - grad p) is
  repeated n times, HbyA = trTU & H, and the pressure equation is
  laplacian(rho trTU, p) = div(phiHbyA) with a tensor diffusivity: the
  face-normal part of Sf & gamma is implicit, the rest explicit through the
  interpolated gradient of p, as OpenFOAM's Gauss laplacian. As OpenFOAM,
  the boundary values of trTU are inv(I A) of the face cells (without the
  resistance).

The rest (energy, pressure limits, relaxation, closed-domain correction,
turbulence) is rhoSimpleFoam's. fvOptions on the pressure equation are
refused by name until implemented.

### Validation

`tests/compressible/porous_validation.sh` runs the angledDuct tutorials
(k-epsilon, a DarcyForchheimer zone at 45 degrees to the axes,
fixedTemperatureConstraint) for 20 iterations with OpenFOAM v1912 and
`vela -strict`, the linear solvers replaced by tight Krylov solves, and
compares U, p, T, phi, k, epsilon, nut and alphat to 1e-6 of the largest
value (in practice 1e-11), with a must-fail control (mu x 1.001):

| Case | Covers |
|---|---|
| explicit | pressure-explicit porosity, as the tutorial |
| implicit | pressure-implicit porosity (nUCorrectors 2), resistance axes along x, y, z |

The implicit case aligns the porosity coordinate system with the axes. With
the tutorial's rotated system, the resistance tensors have off-diagonal
terms, and the Debian/Ubuntu OpenFOAM v1912 binaries compute `trTU & v`
wrongly in odd-numbered cells (the product is written into the temporary it
is reading, so the y component uses the new x); VelaCFD computes the
product as written. The duct is still at 45 degrees to the resistance axes,
so the off-diagonal part of the pressure Laplacian is exercised.

## rhoPimpleAdiabaticFoam: isentropic aeroacoustics

`velaRhoPimpleAdiabatic` (or `vela` with `application
rhoPimpleAdiabaticFoam`) is OpenFOAM v1912's solver for weakly compressible
flow at low Mach number, where the temperature follows the pressure
isentropically instead of from an energy equation:

- the momentum equation is rhoPimpleFoam's; the pressure equation is
  ddt(psi, p) + div(phiHbyA) - laplacian(rhorAUf, p) = 0 with the
  Rhie-Chow face velocity of the solver (rho interpolate(U) plus
  rhorAUf interpolate(grad p), with `ddtCorr` on the volumetric flux
  `phiByRho` and the `alphaCorr` relaxation correction), and the standard
  formulation on the boundary faces;
- after each pressure corrector, rho = psi p from the thermophysical model;
- the "energy" step sets T = T0 (p/p0)^((gamma - 1)/gamma), with T0 and p0
  from `mixture/equationOfState` and gamma = Cp/Cv (which must be uniform),
  then psi = 1/((Cp - Cv) T) with the heat capacities of the previous
  temperature;
- `phiByRho` is written with the other fields;
- `backward <coefficient>` in `ddtSchemes` sets the `ddtCorr` coupling
  coefficient (the tutorial's `backward 1`), as for every solver.

Refused by name: `local yes` in `equationOfState`, `transonic`, local time
stepping, ddt schemes other than Euler and backward, the partialSlip,
fixedNormalSlip, wedge, pressureInletOutletVelocity and directionMixed
velocity conditions, coupled patches,
fvOptions on the pressure equation and parallel runs.

### Validation

`tests/compressible/adiabatic_validation.sh` runs the rutlandVortex2D
tutorial (a vortex convected through non-reflecting `waveTransmissive`
outlets, backward time scheme) serially for 100 time steps with OpenFOAM
v1912 and `vela -strict`, the linear solvers replaced by tight Krylov
solves, and compares U, p, T, phi, rho and phiByRho to 1e-6 of the largest
value (in practice 1e-11, the written precision), with a must-fail control
(Cp x 1.001). The tutorial's initial vortex comes from a coded function
object; `rutland_vortex.py` writes the same cell values.

## sonicLiquidFoam: compressible liquid

`velaSonicLiquid` (or `vela` with `application sonicLiquidFoam`) is
OpenFOAM v1912's solver for the laminar, isothermal flow of a liquid with
constant compressibility: there is no thermophysical model, the density is
rho = rho0 + psi (p - p0) with `rho0`, `p0` and `psi` from
`constant/thermodynamicProperties`, and the viscosity `mu` comes from
`constant/transportProperties`. As OpenFOAM:

- the continuity equation is solved at the start of each step and after
  each pressure corrector;
- every outer iteration solves ddt(rho, U) + div(phi, U) -
  laplacian(mu, U) = -grad(p) (no relaxation, always solved);
- each corrector sets U = rAU H, phid = psi (flux(U) + rhorAUf
  ddtCorr(rho, U, phi)/interpolate(rho)) with rhorAUf = interpolate(rho
  rAU), phi = (rho0 - psi p0)/psi phid, and solves ddt(psi, p) + div(phi) +
  div(phid, p) - laplacian(rhorAUf, p) = 0 (pFinal on the last outer
  iteration), then phi += the pressure flux and U -= rAU grad(p);
- the step ends with rho = rho0 + psi (p - p0);
- U, p, rho and phi are written.

Refused by name: time schemes other than Euler, non-orthogonal correctors
(sonicLiquidFoam has no loop for them), the partialSlip, fixedNormalSlip,
wedge and directionMixed velocity conditions. Decomposed runs and coupled
patches work (the ddtCorr flux correction applies on processor and cyclic
faces, not on cyclicAMI faces); the decomposed decompressionTank is in
[`parallel/parallel_validation.sh`](../tests/parallel/parallel_validation.sh). MRF zones, fvOptions and a momentum transport model are
not used by sonicLiquidFoam and are reported as ignored.

### Validation

`tests/compressible/sonic_liquid_validation.sh` runs the decompressionTank
tutorial (water at 100 bar leaving a tank through a nozzle, a
symmetryPlane axis) to its end time (200 steps) with OpenFOAM v1912 and
`vela -strict`, the linear solvers replaced by tight Krylov solves, and
compares U, p, rho and phi to 1e-6 of the largest value (in practice
1e-12, the written precision), with a must-fail control (psi x 1.001).

## rhoCentralFoam: density-based central schemes

`velaRhoCentral` (and `vela` with `application rhoCentralFoam`) runs the
density-based solver for high-speed flow with shocks: the semi-discrete
central schemes of Kurganov and Tadmor in the form of Greenshields et al.
(Int. J. Numer. Meth. Fluids 63, 2010), step by step as OpenFOAM v1912:

- face states of rho, rhoU, rhoE, U, 1/psi and e by directed interpolation
  to the owner and neighbour sides with the `reconstruct(rho)`,
  `reconstruct(U)` and `reconstruct(T)` interpolation schemes (vanLeer,
  vanAlbada, Minmod, linear, ...);
- the local wave speeds and the flux weights of `fluxScheme Kurganov`
  (default) or `Tadmor` in `system/fvSchemes`;
- explicit Euler updates of rho, rhoU and rhoE (logged as OpenFOAM's
  `diagonal` solver lines), then U and e from the conserved variables,
  p = rho/psi;
- with a viscosity (any cell with mu > 0), the implicit viscous correction
  of U (`laplacian(muEff,U)` and `div(tauMC)`), the viscous work
  `sigmaDotU` in the energy update and the implicit conduction correction
  of e, solved with the `U` and `e` entries of `fvSolution`;
- with a turbulence model (any RAS or LES model of the compressible
  solvers), muEff = mu + rho*nut in the viscous terms, alphaEff =
  CpByCpv*(alpha + alphat) in the conduction correction (alphat from its
  wall functions), and `turbulence->correct()` with the step's mass flux at
  the end of each step (model equations solved with their non-`Final`
  `fvSolution` entries, as OpenFOAM: rhoCentralFoam has no PIMPLE loop);
- the Courant number of the central scheme (`maxCo`, `adjustTimeStep`,
  `maxDeltaT`), computed from the wave speeds of the previous step as in
  OpenFOAM;
- or local time stepping (`ddtSchemes { default localEuler; }`, every ddt
  entry `localEuler`): rhoCentralFoam's `setRDeltaT.H`, rDeltaT =
  max(1/maxDeltaT, sum of the face wave speeds/(2 maxCo V)) per cell
  (`maxCo`, `maxDeltaT` and `rDeltaTSmoothingCoeff`, default 0.02, from
  `controlDict`), smoothed (also across cyclic and processor faces); the
  boundary takes the cell values, and rDeltaT is written.

It needs `hePsiThermo` with `sensibleInternalEnergy` (`const` or `sutherland`
transport, `hConst`, `eConst` or `janaf`) and the Euler or localEuler time
scheme. Decomposed runs (`-parallel`) are supported. Fields
written: U, p, T and rho (OpenFOAM writes no flux). The Gauss-Seidel
smoother is multicoloured in VelaCFD, so with the tutorials' loose `U`
tolerance (`relTol 0.01`) viscous runs agree with OpenFOAM to the solver
tolerance rather than to round-off.

As in OpenFOAM v1912's rhoCentralFoam, fvOptions act only on the
turbulence model equations (their sources for rho, U and e are not
applied) and `constant/MRFProperties` is not read; the log says so.

`application rhoCentralDyMFoam;` runs the same on a moving mesh (a
`dynamicMotionSolverFvMesh` in `constant/dynamicMeshDict`), as OpenFOAM
v1912's rhoCentralDyMFoam: the time step is set first, from the previous
step's Courant number (none at the first step, so it grows by 1.2), then
the mesh moves (the motion solver's non-final settings: there is no PIMPLE
loop) and the fluxes are built on the moved mesh with the volume fluxes
relative to the motion (`phiv -= meshPhi`) and the pressure work absolute
(`phiEp += meshPhi (a_pos p_pos + a_neg p_neg)`); the explicit updates and
the viscous corrections take the old cell volumes on their old levels.
There is no correctPhi, face momentum or dpdt. Local time stepping on a
moving mesh is refused.

Refused by name until implemented: other time schemes, `heRhoThermo` and
the enthalpy.

The biconic25-55Run35 tutorial (JANAF nitrogen, local time stepping,
`maxwellSlipU` and `smoluchowskiJumpT` on a 0.1 degree wedge) runs, but on
its slightly warped wedge mesh the viscous terms differ from OpenFOAM by
about 6e-8 per step in the cells next to the axis (the inviscid part
matches exactly), so it is not in the gate yet.

### Validation

`tests/compressible/rho_central_validation.sh` runs the rhoCentralFoam
tutorials with OpenFOAM v1912 and `vela -strict` and compares U, p, T and
rho, and the model fields, nut and alphat in the turbulent cases (at most
1e-6 of the largest value; in practice 1e-14 to 6e-8) and
every time step of the adjustable time stepping:

| Case | Covers |
|---|---|
| shockTube (to t = 0.007) | Kurganov, vanLeer, setFields initial state |
| forwardStep (to t = 0.05) | Mach 3, slip and symmetryPlane, inletOutlet |
| forwardStepTadmor | `fluxScheme Tadmor` |
| forwardStepViscous | mu 5e-3: viscous U and e corrections, sigmaDotU |
| obliqueShock (to t = 0.5) | oblique shock reflection |
| forwardStepKOmegaSST, -KEpsilon, -SpalartAllmaras, -KEqn | turbulent forwardStep (mu 5e-4, no-slip step with wall functions and compressible::alphatWallFunction): RAS k-omega SST, k-epsilon, Spalart-Allmaras with nutUSpaldingWallFunction, LES kEqn |
| LadenburgJet60psi (to t = 2e-5) | the tutorial from its converged 0 directory: axisymmetric wedge mesh, Sutherland viscosity, `waveTransmissive` outlet, `totalPressure` and `totalTemperature` freestream |
| LadenburgJetLTS (200 steps) | the same with local time stepping: `localEuler`, smoothed rDeltaT (also compared) and the `waveTransmissive` outlet on its per-cell time step |
| forwardStepRarefied | viscous forwardStep with the step a `maxwellSlipU` (thermal creep and curvature) and `smoluchowskiJumpT` wall |
| forwardStepLTS (60 steps) | viscous forwardStep with local time stepping, JANAF thermodynamics (both coefficient ranges) and Sutherland viscosity; also compares rDeltaT |
| forwardStepFvOptions | k-omega SST with fvOptions sources for U, e and k (only k's applied) and an MRFProperties file (not read) |
| movingCone (to t = 2e-6, about 900 steps) | rhoCentralDyMFoam: the tutorial's cone moving at 160 m/s (velocityComponentLaplacian motion, movingWallVelocity, viscous, wedge); also meshPhi and cellMotionUx (~8e-10; the whole tutorial, 8650 steps to 2e-5, agrees to 7e-9 with identical time steps) |

forwardStep is chaotic over long times (OpenFOAM's own round-off grows to
5e-4 by t = 0.5), so the gate stops at t = 0.05. Each comparison has a
must-fail control (Cp, or mu in the viscous case, x 1.001 must fail), and a
determinism gate runs forwardStep twice with binary output (identical
bytes) and once with Cp changed by one ULP (different bytes). The
decomposed viscous forwardStep (4 processes) is in
`tests/parallel/parallel_validation.sh`, and `test_rho_central` (ctest, any
device) runs Sod's shock tube: mass conservation, the shock position of the
exact solution, and determinism.
