# Numerics: finite-volume operators and linear solvers

This page maps OpenFOAM's `fvSchemes`/`fvSolution` vocabulary to VelaCFD's
`vela::fv` and `vela::linalg` modules, and lists where VelaCFD deliberately
differs to run well on GPUs.

## Building blocks

| OpenFOAM | VelaCFD | Notes |
|---|---|---|
| `lduAddressing`, `lduMatrix` | `linalg::LduAddressing`, `linalg::LduMatrix` | Same lower/upper/diag layout. A column-sorted row gather (signed face entries) replaces face loops with scatter, so SpMV and assembly need no atomics. |
| `volScalarField`, `volVectorField` | `fv::VolField<scalar>`, `fv::VolField<Vec3>` | Internal values plus boundary-face values in device memory. |
| `surfaceScalarField` | `fv::SurfaceField<scalar>` | All faces, internal first. |
| `fvPatchField` coefficients | `fv::PatchField<T>` | `valueInternalCoeffs`, `valueBoundaryCoeffs`, `gradientInternalCoeffs`, `gradientBoundaryCoeffs` with OpenFOAM's definitions. |
| `fvMatrix<Type>` | `fv::FvMatrix<T>` | `source`, `internalCoeffs`, `boundaryCoeffs`, `faceFluxCorrection`, `relax`, `setReference`, `A()`, `H()`, `H1()`, `flux()`, `solve()` (optionally `solve(eqn == su)` without modifying the stored equation). Same sign conventions. |
| `fvc::`, `fvm::` | `fv::fvc::`, `fv::fvm::` | See below. |

Everything runs as device kernels: face loops for face quantities, and
cell loops that gather their faces through `FvMeshView::cellFaces` for cell
quantities. Results are deterministic run to run.

`fv::FvSchemes` looks up schemes by OpenFOAM term name (`div(phi,U)`,
`grad(p)`, ...) with the `default` fallback, and `fv::solverControls` /
`fv::relaxFactor` read fvSolution entries (`include/vela/fv/fv_dicts.hpp`).
`fvc::div` of a cell tensor field (Gauss linear) serves the explicit
`div(nuEff*dev2(T(grad(U))))` stress term.

## Schemes (`fvSchemes`)

Entry strings are parsed by `parseGradScheme`, `parseDivScheme`,
`parseLaplacianScheme`, `parseSnGradScheme`, `parseDdtScheme`.

- **gradSchemes**: `Gauss linear`, `leastSquares`, `cellLimited Gauss linear <k>`,
  `cellLimited leastSquares <k>`.
  `iterativeGauss <interp> <n>` (OpenFOAM v2412) is Gauss linear (whatever
  the named interpolation) followed by n passes that add, on internal faces,
  the skew correction vector (Cf - C_P minus its part along d) dotted with
  the linear face value of the last gradient. `faceLimited <grad> <k>` and
  `faceMDLimited <grad> <k>` (v2412) bound each face by its two cell values
  (and fixed-value boundary faces by the patch value), widened by
  (1/k - 1)(max - min): faceLimited scales each cell gradient by the
  smallest ratio over its faces (for vectors on gradf = (Cf - C).grad, with
  OpenFOAM's owner-side-only widening), faceMDLimited moves it face by face
  as cellMDLimited does. These three refuse meshes with cyclic or processor
  patches. `Gauss pointLinear` places each face's fan point, as OpenFOAM
  does, with the weight of the face numbered like the owner cell.
  `leastSquares` has OpenFOAM v1912's
  weights: |Sf|/|d|^2 times 1 - w (owner) or w (neighbour) on internal
  faces, |Sf|/|d|^2 with the patch-normal delta n (n.(Cf - C)) on boundary
  faces, and the inverse of the 2D tensor taken as OpenFOAM's
  `inv(symmTensorField)` does (the empty direction is decided by the first
  cell). It is therefore exact for linear fields only away from the boundary.
  `Gauss cubic` (scalar and vector fields) takes face values linear plus
  OpenFOAM's cubic correction, built from the Gauss linear gradient of each
  component; the correction is zero on boundary faces, and meshes with
  cyclic or processor patches are refused.
  `cellMDLimited <grad> <k>` is OpenFOAM's multi-directional limiter: the
  neighbour bounds widened by (1/k - 1)(max - min), then for each face of
  the cell in face order, where d.grad leaves a bound, grad moves along d
  by just enough to meet it (k below SMALL leaves the gradient unlimited).
- **divSchemes**: `Gauss` with `upwind`, `linear`, `linearUpwind grad(...)`,
  `LUST grad(...)`, `cubic` (scalar and vector fields), `midPoint`, `limitedLinear <k>`, `vanLeer`, `vanAlbada`, `MUSCL`, `Minmod`,
  `SuperBee`, `UMIST`, `QUICK`, `SFCD`, the `V`
  variants (`limitedLinearV`, `linearUpwindV`, `QUICKV`, ...), the `01` variants (treated as
  their parent), and the `bounded` prefix. TVD limiters use OpenFOAM's
  `NVDTVD` / `NVDVTVDV` gradient ratio; for vectors without the `V` suffix the
  limiter is computed on `magSqr(U)`, as OpenFOAM does. `linearUpwindV`
  limits the explicit correction so the face value stays inside the range
  set by the upwind cell in the direction of the cell difference.
  `DEShybrid <scheme1> <scheme2> <delta> CDES U0 L0 sigmaMin sigmaMax
  OmegaLim` (OpenFOAM v1912, Travin et al. 2000) blends the weights and
  corrections of two of these schemes face by face, (1 - sigma) scheme1 +
  sigma scheme2, with sigma from the velocity gradient, nuEff and the
  turbulence model's LES delta field (`delta`, or `hmax` of IDDESDelta),
  recomputed at every use and linearly interpolated to the faces. It needs
  an incompressible solver with a turbulence model.
  `localBlended <scheme1> <scheme2>` (OpenFOAM v1912) blends them face by
  face as f scheme1 + (1 - f) scheme2, f the face field
  `<field>BlendingFactor` that a `stabilityBlendingFactor` function object
  makes (`result UBlendingFactor` for U); without that field the run stops,
  as in v1912.
  `cellCoBlended <Co1> <scheme1> <Co2> <scheme2>` (OpenFOAM 13) blends
  them with f = 1 - clamp((Co_f - Co1)/(Co2 - Co1), 0, 1), where Co_f is
  the linear face interpolate of the cell Courant number
  0.5 deltaT sum|phi|/V. A mass flux such as rhoPhi is divided by
  interpolate(rho) first.
- **laplacianSchemes**: `Gauss linear corrected | uncorrected | orthogonal |
  limited [corrected] <c>`. The non-orthogonal correction is explicit and
  stored as `faceFluxCorrection`, so `fvMatrix::flux()` includes it.
  OpenFOAM v2412's `relaxed` (also `limited relaxed <c>`, and in
  snGradSchemes) blends each correction with the field's previous unrelaxed
  one, relax*new + (1 - relax)*old, where relax is the field relaxation
  factor `snGrad(<field>)` (the run stops if none applies); limited then
  acts on the relaxed correction. It is refused in other dialects (they
  have no such scheme) and, for now, outside the incompressible solvers
  (simpleFoam, pimpleFoam and their relatives).
- **ddtSchemes**: `steadyState`, `Euler`, `backward` (falls back to Euler for
  the first step), `CrankNicolson <psi>` (psi in [0, 1]; 1 is pure
  Crank-Nicolson, 0 is Euler). CrankNicolson follows OpenFOAM's form: the
  first step is Euler, later steps use the coefficient 1 + psi and keep the
  stored old-time derivative of each field (`ddt0`), so the momentum
  equation matches OpenFOAM to round-off. The `ddtCorr` flux correction in
  the pressure equation keeps OpenFOAM's off-centred history of U and phi,
  advanced on every pressure corrector, so U, p and phi match OpenFOAM to
  round-off as well (1e-12 on the developing cavity flow).
  On a moving mesh (pimpleFoam, interFoam and interIsoFoam; other solvers
  refuse it) CrankNicolson also follows v1912: the old levels sit in their
  own volumes (`V0`, `V00`, the latter created as a copy of `V0` on first
  use), `ddtCorr` uses the mesh-face velocity `Uf` and its off-centred
  history, and the mesh flux seen through `fvc::meshPhi(U)` (relative and
  absolute fluxes, `movingWallVelocity`, kEpsilon's divU) is itself
  off-centred: `(1 + psi) meshPhi - psi meshPhiCN_0`, where `meshPhiCN_0`
  is advanced from the previous step's mesh flux on every such use, not
  once per step. Like every stored `ddt0` field, it is created in the first
  step and not evaluated there. A restart with a written `meshPhiCN_0` is
  refused.

## Boundary conditions

`fixedValue`, `zeroGradient`, `fixedGradient`, `mixed`,
`calculated`, `extrapolatedCalculated`, `noSlip`, `movingWallVelocity` (as
fixedValue on a static mesh; the wall's motion on a moving mesh),
`rotatingWallVelocity` (`origin`, `axis`, `omega` as a function of time),
`translatingWallVelocity` (`U` as a function of time, its component normal to
each face removed; evaluated when read, so the file's `value` is unused),
`fixedShearStress` (wall velocity t (t . (tau/(nuEff deltaCoeff) + U_P)),
t = tau/|tau|, with the momentum transport model's nuEff),
`inletOutlet`, `outletInlet`, `fixedFluxPressure` (gradient set by
the solver through `MixedPatchField::refGrad()`), `empty`, `symmetryPlane`,
`symmetry`, `slip`, `wedge`, `cyclic`, `cyclicAMI`, `cyclicACMI` and `cyclicPeriodicAMI` (translational or rotational, see
[architecture.md](architecture.md#coupled-patches-velameshcouplinghpp)), and the
wall functions of the turbulence models, and `processor` in decomposed runs
([parallel.md](parallel.md)). `cyclicSlip` is read as `cyclic` (it differs
only for point motion, which Vela's motion solvers do not use on it). Other
coupled types (`cyclicRepeatAMI`, ...) are refused by name.

Jump cyclics (`fv/jump_cyclic.hpp`, scalar fields on `cyclic` pairs,
serial runs): `fixedJump` (the owner's `jump` list), `uniformJump`
(`jumpTable` Function1 of time), `fan` (`jumpTable` Function1 of the face
velocity max(phi/|Sf|, 0), optionally area-averaged with `uniformJump`, with
`nonDimensional`/`rpm`/`dm`) and `porousBafflePressure` (jump
-sign(Un)(D nu + I |Un|/2)|Un| length, times the face density for a pressure
in Pa; `uniformJump` takes the plain mean of Un; nu is the momentum transport
model's laminar viscosity). As in OpenFOAM the owner patch (the lower patch
index) holds the jump: the neighbour value is psi_nbr - jump on its side and
psi_nbr + jump on the other. VelaCFD shifts the ghost values by it, so
interpolation, gradients, H and the fluxes see it, and adds it to the
source of the field's own solve, with the residual normalisation computed
on OpenFOAM's affine form (`LduMatrix::setNormShift`). The jump updates when
the field's coefficients update (matrix assembly, or the next boundary
correction). Vector fields take `fixedJump`, `uniformJump` (a vector
`jumpTable`) and `swirlFanVelocity` (OpenFOAM's tangential fan swirl: the
owner's jump is (axis x (Cf - origin)) / |...| times
|p_owner - p_neighbour| / (rEff fanEff rpm pi/30), or with the face's own
radius when `useRealRadius` is on and rInner < r < rOuter; `origin` defaults
to the patch centre and the pressure difference is divided by rho for a mass
flux). For vectors the jump enters the source of the segregated component
solves only, without the scalar norm shift, as in v1912. `fan` and
`porousBafflePressure` stay scalar-only, as in OpenFOAM. `fixedJumpAMI` and
`uniformJumpAMI` (scalar fields on `cyclicAMI` pairs, rotational ones
included) take the owner's jump on the owner's faces and the owner's jump
interpolated with the AMI weights on the neighbour's faces (zero on faces
below lowWeightCorrection), coupled in the solve as the cyclic jumps are.
v1912 implements their matrix coupling for scalars only, so vector ones are
refused. On a compressible solver's temperature the energy takes
`energyJumpAMI`: the owner's jump is he(p, T jump) with the face cells'
composition, as `energyJump`, and the neighbour's is interpolated from it. `fanPressure` is
`totalPressure` with p0 raised (`direction in`) or lowered (`out`) by the
fan curve (`file` read with the openFoam reader, clamp) at the patch's
volume flow rate.

Active baffles (pimpleFoam, simpleFoam and PDRFoam, serial runs): a `U`
wall patch with `activeBaffleVelocity` or
`activePressureForceBaffleVelocity` shares its faces with a `cyclicPatch`
pair (as OpenFOAM's PDRMesh makes them). Once per time step, at the
first momentum matrix, the open fraction moves and the face areas of
both cyclic halves become the open fraction times their initial areas,
and the wall's one minus it; the weights and delta coefficients are kept,
as v1912 rescales only `Sf` and `magSf`. `activeBaffleVelocity` moves
the fraction by `min(deltaT/openingTime, maxOpenFractionDelta)` in the
direction of `orientation` times the sign of the force difference across
the cyclic (each side's cell pressure times its initial face areas; a
zero difference counts as positive); `activePressureForceBaffleVelocity`
is described in [PDRFoam](pdr.md). The open fraction is written with `U`
and read back on a restart. `p` must be the solved pressure.

Derived conditions (`derived_patch_fields.cpp`), each checked against
OpenFOAM v1912 unless noted:

- `uniformFixedValue` with a Function1 `uniformValue` (constant, table,
  tableFile (`file` with a list of `(x y)` pairs), csvFile, polynomial,
  sine, square, ramps, and `scale`: a scalar Function1 `scale`
  times a Function1 `value`; `fv/function1.hpp`).
- `flowRateInletVelocity`: `volumetricFlowRate` or `massFlowRate`, as a
  Function1 of time, optional `extrapolateProfile`. A mass flow rate uses
  the density field named by `rho` (default rho) in the compressible
  solvers, else the constant `rhoInlet`.
- `flowRateOutletVelocity`: `volumetricFlowRate` (Function1 of time). The
  adjacent cell velocity keeps its tangential part; its outward normal part
  (inflow removed) is scaled to the flow rate when its rate is above half
  of it, else raised by the missing rate over the patch area, as v1912.
  Evaluated at construction when the file has no `value`. `massFlowRate`
  is refused.
- `variableHeightFlowRateInletVelocity` (interFoam weirOverflow): the
  inlet flow rate `flowRate` (Function1 of time) carried by the wetted part
  of the patch, `U = n avgU alpha` with alpha the face values of the phase
  fraction named by `alpha` clipped to [0, 1] and `avgU = -flowRate/sum(|Sf|
  alpha)`.
- `variableHeightFlowRate` (phase fraction): where the flux enters (phi <
  -SMALL) the value is the cell value clipped to [`lowerBound`,
  `upperBound`] (0 below the lower bound, 1 above the upper bound),
  elsewhere zero gradient. Like every v1912 mixed condition it ignores
  field assignment: interFoam's under-relaxed MULES correction leaves its
  last evaluated values.
- `outletPhaseMeanVelocity` (interFoam DTCHull): mixed condition that sets
  the alpha-weighted mean normal velocity of the zero-gradient values to
  `Umean`: refValue 0 and valueFraction 1 - Umean/Uzg when that mean Uzg
  is at least Umean, else refValue (Umean + Uzg) n and valueFraction 1 -
  Uzg/Umean. These three are validated against v1912 interFoam in
  `tests/multiphase/inter_free_surface_bcs_openfoam_validation.sh` (the
  weirOverflow tutorial and a 2-D channel, ~1e-13 to 1e-9).
- Field files: `referenceLevel` is added to the internal values and to
  every patch value, as OpenFOAM does when reading (the RAS fluidisedBed's
  `Theta.particles`).
- `interstitialInletVelocity`: `inletVelocity/alpha`, the face value of
  the phase fraction named by `alpha` (Euler-Euler fluidised beds).
- `surfaceNormalFixedValue`: `refValue` along the face normal, optional
  Function1 `ramp`.
- `pressureInletOutletVelocity`: zero gradient for outflow, normal-direction
  value from the flux for inflow (directionMixed). As in v1912 the first
  boundary value is the file's `value`, not an evaluation of the condition.
- `pressureInletVelocity`, `pressureInletUniformVelocity`,
  `pressureDirectedInletVelocity`: fixed values from the patch flux,
  `n phi/|Sf|` (divided by the face density for a mass flux), the patch
  average of its normal component (uniform), or along `inletDirection`
  `d phi/((n.d)|Sf|)`. `pressureDirectedInletOutletVelocity` and
  `pressureNormalInletOutletVelocity` are the mixed inlet-outlet forms
  (value fraction 1 where the flux enters, zero gradient elsewhere) and
  start from the file's `value`. As in v1912 all five are assignable: the
  momentum corrector writes the projection of `HbyA - rAU grad(p)` onto the
  inflow direction. `rotatingPressureInletOutletVelocity` is
  `pressureInletOutletVelocity` whose tangential inflow velocity is that of
  a frame rotating at `omega` (Function1 of time) about `origin`/`axis`,
  set at start-up as v1912 does.
- `rotatingTotalPressure`: `totalPressure` with the inflow velocity
  measured in the frame rotating at `omega` about `origin`/`axis`.
- `plenumPressure` (compressible solvers): a lumped plenum of volume
  `plenumVolume` fed by `supplyMassFlowRate` at `supplyTotalTemperature`;
  its density and temperature advance each time step from the patch mass
  flow, the inflow face pressure is the isentropic exit pressure through
  `inletAreaRatio` and `inletDischargeCoefficient`, outflow faces never fall
  below the plenum pressure, relaxed over `timeScale`. `plenumDensity` and
  `plenumTemperature` are written back for restarts.
- `pressureInletOutletParSlipVelocity`: zero gradient for outflow; for
  inflow the cell's tangential velocity plus the normal velocity of the
  flux, `Ut + n phi/|Sf|` (mixed). Starts from the file's `value`.
- `fixedNormalInletOutletVelocity`: the normal component from the
  `normalVelocity` sub-condition (`fixedValue` or `uniformFixedValue`), the
  tangential components zero gradient, or with `fixTangentialInflow yes`
  fixed to `normalVelocity`'s where the flux enters (directionMixed,
  valueFraction `n n`). As in v1912 both conditions are assignable: `HbyA`
  keeps its own boundary values on them, and a field assignment keeps the
  fixed normal component.
- `waveSurfacePressure` (potentialFreeSurfaceFoam's `p_gh`; see
  multiphase.md).
- `cylindricalInletVelocity`: `axialVelocity`, `radialVelocity` and `rpm`
  (Function1s of time) about `origin` (or `centre`) and `axis`:
  `U = (omega a) x d + axialVelocity a + radialVelocity d/|d|`, with `d` the
  face centre's distance from the axis and `omega = rpm pi/30`.
- `swirlInletVelocity`: `axialVelocity`, `radialVelocity` and
  `tangentialVelocity`, Function1s of the face's distance `r` from the
  axis through `origin` (not of time): `U = axial a + radial d/r +
  tangential a x d/r`. In Foundation cases (OpenFOAM 13, 14) the speeds are
  constants, `omega` or `rpm` may replace `tangentialVelocity`, `origin` and
  `axis` default to the patch centre and its inward normal, and without a
  `value` entry the condition starts from its own values.
- `atmBoundaryLayerInletVelocity`, `atmBoundaryLayerInletK`,
  `atmBoundaryLayerInletEpsilon`: inletOutlet conditions whose inlet value
  is the neutral atmospheric boundary layer (Hargreaves and Wright), with
  `U* = kappa Uref/ln((Zref + z0)/z0)` and `z = zDir . Cf`:
  `U = flowDir U*/kappa ln((z - zGround + z0)/z0)`, `k = U*^2/sqrt(Cmu)`,
  `epsilon = U*^3/(kappa (z - zGround + z0))`. `flowDir`, `zDir`, `Uref`
  and `Zref` are Function1s of time; `z0` and `zGround` per-face values
  (`uniform`, `nonuniform` or `constant`); `kappa` 0.41 and `Cmu` 0.09 by
  default. Without a `value` entry the patch starts at the profile.
- `scaledFixedValue`: the fixed-value condition of the `refValue`
  sub-dictionary times `scale`, a Function1 of time (a uniform
  PatchFunction1 only).
- `uniformMixed` (OpenFOAM v2412; scalars and vectors): `refValue` =
  `uniformValue`, `refGradient` = `uniformGradient`, value fraction
  `uniformValueFraction` when both are given (1 with a value only, 0 with
  a gradient only). Each is a Function1 of time or a patch `expression`
  (below); so is the `uniformValue` of `uniformFixedValue` in v2412 cases
  (`type expression; expression "..."; variables (...);`).
- `exprFixedValue`, `exprMixed` (scalars and vectors): patch expressions in
  the language of `setExprBoundaryFields`, evaluated at every update:
  `valueExpr` (the fixed value, or the mixed `refValue`), `gradientExpr`
  and `fractionExpr` (mixed; without one, or with `"0"` or `"1"`, the value
  fraction is 1 as in OpenFOAM v1912). Field names give the field's values
  on the patch (the run's vol fields, the condition's own field, and
  surface scalar fields such as `phi`). The `variables` are evaluated
  again before each update; `name{patch} = expr` evaluates `expr` on
  another patch (`{internalField}`: on the cells) and takes the plain
  average, as v1912. `storedVariables`, `delayedVariables`, `globalScopes`,
  `timelines`, lookup tables and `evalOnConstruct` are refused, and so is a
  condition without a `value` entry. VelaCFD writes the mixed
  coefficients it read, while OpenFOAM writes the current ones, so right
  after a restart the boundary values can differ until the first update.
- `exprValue` (point fields, `pointDisplacement` of `sixDoFRigidBodyMotion`
  and `rigidBodyMotion`): a point-patch expression evaluated each time the
  body moves the mesh, after the body has set the displacement, in patch
  order with the `fixedValue` patches. Point values come from `pts()` (the
  patch points before the move), `point(value)` (a number, `Zero`, `pi()`,
  `degToRad()`, `radToDeg()`, `time()`, `true` or `false`) and
  `pointDisplacement`, whose values on the condition's own points are its
  previous values (v1912 puts them back before the update); numbers and
  face values do not combine with point values, `weightAverage` and
  `weightSum` of point values are unweighted. `faceToPoint` and
  `pointToFace` stop, as they do in v1912 (which interpolates the wrong way
  in both). v1912's Laplacian motion solvers stop on an `exprValue` patch
  (their cell motion field would get the finite-volume type `exprValue`),
  and so does VelaCFD.
- `phaseHydrostaticPressure`: mixed with value fraction = the face's
  `phaseFraction` (default alpha) bounded to [0, 1] and reference value
  `pRefValue + rho g.(Cf - pRefPoint)`; the file's `value` at the start.
- `outletMachNumberPressure` (compressible solvers): from the old-time
  boundary p and the boundary U relaxed towards its old-time value, the
  total pressure `p (1 + (gamma-1)/2 Mb^2)^(gamma/(gamma-1))` with `Mb` the
  patch-mean Mach number; then the static pressure of the patch-mean
  target Mach number (`M` when `choked`, else from `pBack`, `A1` and `c1`
  through the nozzle relation), relaxed towards the old-time p by `relax`.
- `fluxCorrectedVelocity`: the zero-gradient value with its normal
  component replaced by `phi / |Sf|` (flux named by `phi`; a mass flux is
  divided by the patch density named by `rho`, as in compressible solvers).
- `totalPressure`: `p0 - 0.5|U|^2` on inflow faces, `p0` on outflow faces
  (kinematic form; compressible forms in docs/compressible.md).
  `uniformTotalPressure` is the same with `p0` a Function1 of time.
- `fixedMean`: zero-gradient profile shifted (or scaled) to `meanValue`.
- `fixedMeanOutletInlet`: the `fixedMean` values where the flux leaves,
  zero gradient where it enters (outletInlet).
- `uniformFixedGradient`: the gradient `uniformGradient`, a Function1 of
  time.
- `fixedProfile`: `profile(direction . Cf - origin)`, a Function1 of the
  distance along the unit `direction`, set at start-up.
- `uniformNormalFixedValue`: `uniformValue` times the face normal, times
  the optional `ramp` (Function1 of time); `uniformValue` is uniform,
  nonuniform or constant per face, or a Function1 of time. Without a
  `value` entry it is evaluated at start-up, as in v1912.
- `outletMappedUniformInlet`: the flux-weighted mean of the field on
  `outletPatch` (area-weighted while the outlet flux is not positive).
- `matchedFlowRateOutletVelocity`: the cells' velocity with its outflow
  normal component scaled (or shifted) so that the flow rate equals the
  inflow through `inletPatch` (volumetric, or mass with `rho` when
  `volumetric no`). As in v1912 it updates the inlet condition itself, so
  after the last corrector the inlet keeps that time's value through the
  next step's momentum equation.
- `inletOutletTotalTemperature`: inletOutlet whose inflow value is the
  total-temperature value `T0/(1 + 0.5 psi (gamma-1)/gamma |U|^2)`.
- `uniformDensityHydrostaticPressure`: `pRefValue + rho g.(Cf - pRefPoint)`
  (solvers with gravity).
- `fixedFluxExtrapolatedPressure`: a `fixedFluxPressure` (gradient set
  from the flux by the pressure equation) whose patches are left out of
  `constrainHbyA`: `HbyA` keeps its extrapolated cell values there instead
  of taking the wall velocity, so the wall-normal part of the momentum
  predictor's flux sets the pressure gradient (v1912's behaviour, in every
  solver that constrains `HbyA`).
- `syringePressure`: the pressure `(psI VsI + ams/psi)/Vs(t)` of a syringe
  whose volume `Vs` grows with the piston (`Ap`, `Sp`, accelerating over
  `tas`..`tae`, decelerating over `tds`..`tde`) and whose gas mass `ams`
  changes with the patch flux each time step; `ams` is written back for
  restarts. As in v1912 the flux is summed over each processor's own faces.
- `timeVaryingMappedFixedValue` (scalars and vectors): values read from
  `constant/boundaryData/<patch>/<time>/<field>` on the sample points of
  `constant/boundaryData/<patch>/points` and mapped to the face centres.
  `mapMethod planarInterpolation` (default) triangulates the samples in
  their own plane after v1912's tie-breaking jitter (`perturb`, default
  1e-5 of the bounding box, v1912's random stream) and interpolates
  linearly in the triangle that holds a face centre, or along the nearest
  edge or from the nearest point outside them; `nearest` takes the nearest
  sample. Values are interpolated linearly between the sample times around
  the current time and the last one is held after it. `setAverage` scales
  them to the area-weighted average stored after each sample list (or
  offsets them when their average is zero); in Foundation cases `dataDir`,
  `sample` (a directory below each time) and `fieldTable` (the file's name)
  are read, and files in `vectorField/` or `scalarField/` are found;
  `offset` adds a Function1 of
  time. As in v1912 the table is the one named after the field
  (`fieldTable` is not read). A local `coordinateSystem` is refused.
- `turbulentDFSEMInlet` (synthetic eddies, Poletto et al.): the mean
  profile `U` plus the fluctuations of eddies seeded in a box of half-width
  `max sigma_x` around the patch, rescaled to the flow rate of the area-mean
  velocity. `R`, `L` and `U` are patch entries or are read from
  `constant/boundaryData/<patch>/` (`mapMethod nearestCell`). The eddies
  are drawn from v1912's random stream (seed 123456), so a case gets
  v1912's inlet to round-off; as in v1912 they are seeded afresh at a
  restart. Serial runs only; `planarInterpolation` and `writeEddies` are
  refused.
- `turbulentDigitalFilterInlet` (`digitalFilter`/`DFM` and
  `reducedDigitalFilter`/`forwardStepwise`/`FSM`): Gaussian random numbers
  on a `planeDivisions` grid, filtered over `L` (time steps and grid cells),
  correlated with the Lund-Wu-Squires factor of `R` and added to `UMean`,
  rescaled to `UMean`'s flow rate. v1912's random stream (seed 1234) and
  quirks are kept: face i takes the grid cell of patch point i; the
  forward-stepwise blend has no effect (v1912 assigns it to a temporary);
  `isContinuous` writes the random boxes for restarts. Where v1912 would
  read past its grid (a patch point on the far edge), the face takes the
  last grid row and a notice says so. Serial runs only; `nearestCell`
  mapping of `constant/boundaryData` only.
- OpenFOAM v2412 forms of both (a case with a v2412 banner):
  `turbulentDigitalFilterInlet` follows v2412's rewrite. A virtual patch
  spans the inlet's bounding box in `n` (`ny nz`) rectangles, each face
  takes the area-weighted mean of the rectangles it overlaps (AMI weights,
  `faceAreaWeightAMI`; `nearestFaceAMI` gives each face the rectangle
  holding its projected centre, ties on a rectangle edge refused), `L` is in time and lengths (divided by
  `deltaT` and the rectangle sizes), `kernelType` is `Gaussian` or
  `exponential` and `fsm` switches on the forward-stepwise blend. `mean` and
  `R` are v2412 PatchFunction1 entries: a value, or `mappedFile` (fields in
  `constant/boundaryData/<patch>`, `mapMethod` nearest or planar,
  `fieldTable`, times interpolated linearly). It also takes scalar fields:
  `L` then holds one time and two plane scales, `R` is the variance (the
  filtered noise is scaled by `sqrt(R)`) and the mean is added with no
  flow-rate correction. `turbulentDFSEMInlet` takes
  `U`, `R` and `L` the same way, scaled by `Uref`/`Lref`, with v2412's eddy
  intensity `scale (10 v0)^m / sqrt(nEddy)`, its closed support and its
  draw order. Both seed their random generators from the clock, as v2412
  does, so two runs differ unless `time()` is fixed. Decomposed runs follow
  v2412 in parallel (gate turbulentInflow2412Parallel): the digital
  filter's random box is drawn on the master and is the same on every
  processor, the bounding box, mean sizes and flow-rate sums are global (in
  OpenFOAM's reduction order) and each processor maps its own faces;
  `constant/boundaryData` is read from the case root. DFSEM draws each
  eddy's inlet area on the master and seeds it on the processor that holds
  that area, sums eddy counts and volumes over the processors and adds
  every processor's eddies to each face. decomposePar writes both
  conditions in v2412's form (non-default entries only, PatchFunction1s
  as `mappedFile` with `<key>Coeffs` or `constant`).
  v2412's `vanDriest` delta takes y and y* from each cell's nearest wall
  face (no y+ cut-off in the wave), which these channel cases need.
- `turbulentInlet` (scalars and vectors): once per time step each face
  value relaxes towards `referenceField` plus a random fluctuation,
  `v = (1 - alpha) v + alpha (ref + rmsCorr cmptMultiply(r - 0.5, fluctuationScale) |ref|)`
  with `rmsCorr = sqrt(12 (2 alpha - alpha^2))/alpha`. `r` comes from
  v1912's random stream (seed 0, faces in order), so a case gets v1912's
  inlet to round-off. As in v1912 the stream restarts at a restart, and
  dynamicKEqn's test filter updates U's conditions while the model is set
  up, which adds one relaxation at the start time. Serial runs only.
- `mapped` on `mappedPatch`/`mappedWall` patches (recycling inlets): the
  field in the cells containing the face centres moved by the patch offset
  (`sampleMode nearestCell`, `interpolationScheme cell`; offsetMode uniform,
  nonuniform or normal), optionally scaled or shifted to `average`
  (`setAverage`). With `sampleMode nearestPatchFace` each face takes the
  boundary value of the `samplePatch` face nearest to its sample point
  (distance to the face polygon), so points past the patch take its edge
  faces. With `sampleMode nearestFace` (no `samplePatch`) each face takes,
  among the faces of the cell whose centre is nearest its sample point, the
  one whose centre is nearest: a patch face gives its boundary value, an
  internal or `empty` face zero, as in OpenFOAM (a face of a cyclic or AMI
  patch is refused). `offsets` may also be written as a field value
  (`nonuniform List<vector>`, as decomposePar writes it). The samples are
  found once at start-up. Checked on the pitzDailyMapped LES tutorial, with
  nearestCell, with the inlet sampling the outlet faces, and with
  nearestFace over outlet and internal faces (serial and on 10 processors). As in OpenFOAM, the
  momentum corrector assigns `HbyA - rAU grad(p)` to the boundary values of
  U's assignable patches (`inletOutlet` keeps its inlet value where the flux
  enters, `pressureInletOutletVelocity` its tangential value) before they
  are re-evaluated in patch order, which a patch sampling a later patch can
  see. A `field` entry naming another field of the same type samples that
  field's current values (wallBoiling1D_3phase's `U.gas2` inlet samples
  `U.gas`). A patch sampling a surface film region (`nearestPatchFace`)
  takes the film's `Tsf` or `Usf` (see
  [surface films](lagrangian.md#surface-films)). Other sample modes, regions and
  interpolation schemes are refused (`[mappedSampleMode]`,
  `[mappedSampleRegion]`, `[mappedInterpolationScheme]`). In decomposed runs a face may sample a
  cell of another processor: the sample points are shared once at
  start-up, and the sampled values are sent each time the condition is
  updated (checked on pitzDailyMapped cut between the inlet and the sampled
  cells).
- `mappedVelocityFlux` (OpenFOAM's mappedVelocityFluxFixedValue, velocity
  only, serial runs): the boundary velocity of the faces sampled by the
  mapped patch (`sampleMode nearestPatchFace` or `nearestFace`; nearestCell
  is an error, as in OpenFOAM), and each time it updates the patch's own
  flux (`phi`) is overwritten with the sampled faces' flux, keeping the sign
  it has there (an outlet's outflow flux stays positive on the inlet; faces
  sampling internal faces get zero). Checked on the two pitzDailyMapped
  variants above (pitzDailyMappedFluxPatchFace, pitzDailyMappedFluxFace).
- `mappedFixedInternalValue` and `mappedFixedPushedInternalValue`: the
  mapped condition, and each time its coefficients update the
  cells next to the patch are overwritten in the field itself: with the
  cells next to the sampled faces (`nearestPatchFace` or `nearestFace`;
  nearestCell is an error, as in OpenFOAM), or with the patch's own new
  values (pushed, any sample mode). As in OpenFOAM the matrix assembly
  updates them, so the solver starts from the overwritten values, and every
  later boundary update outside a solve (after the pressure correction)
  overwrites the cells again. In decomposed runs the cells of sampled faces
  on other processors are sent; a decomposition that puts the written cells
  on a processor boundary is refused (`[mappedInternalValueParallel]`:
  OpenFOAM's processor patches keep their previous values there). Checked on
  a 2-D channel whose inlet samples its outlet, serial and over 2
  processors.
- `fixedInternalValue`: zero gradient; in the epsilon and omega equations
  of the RAS models the cells next to the patch are held at their current
  values (as the wall-function cells are), OpenFOAM's
  `boundaryManipulate`. Elsewhere it acts as zero gradient, as in
  OpenFOAM. Checked with kEpsilon (TJunction) and kOmegaSST (pitzDaily).
- `pressurePIDControlInletVelocity` (serial runs): a uniform inlet
  velocity -n Q/A. Q is the flow rate that a lossless analysis of the duct
  between the faceZones `upstream` and `downstream` gives for the target drop
  `deltaP` (transient: the quadratic with the L/A inertia term,
  `shapeFactor` blending a linear and a step area change; steady when the
  default ddt scheme is steadyState: sqrt(deltaP/a)), corrected by a PID
  controller (gains `P`, `I`, `D`) on the difference from the flow rate
  the measured drop gives. The measured drop is the area-weighted mean of
  the linearly interpolated pressure over each zone. As in OpenFOAM only
  internal faces are averaged (a zone with no internal faces is an error here;
  OpenFOAM divides by a zero area). The old flow rate and errors advance
  once per time step. `error` and `errorIntegral` are read from the file
  but not written back, so a restart begins from the file's values.
  Checked on pitzDaily with the zones at x = 0.206 and inside the
  contraction (pitzDailyPIDControl on pimpleFoam, pitzDailyPIDControlSteady
  on simpleFoam).
- `codedFixedValue` and `codedMixed`: values (or mixed parameters) from C++
  in the case, compiled at run time ([coded.md](coded.md)).
- `freestream` (inletOutlet with `freestreamValue`). `freestreamVelocity`
  and `freestreamPressure` blend between fixed value and zero gradient by the
  direction of the face velocity. Both match OpenFOAM (airFoil2D
  validation case).
- `turbulentIntensityKineticEnergyInlet`, `turbulentMixingLength
  DissipationRateInlet`, `turbulentMixingLengthFrequencyInlet` (inletOutlet
  with the inflow value from U, k and `Cmu`).

Time-dependent conditions read the current time and the fields they need (U,
p, phi, k) from the `FieldRegistry` of the `FvContext`. As in OpenFOAM, a
condition updates its coefficients once per matrix assembly
(`updateCoeffs`), and conditions of fixedValue kind write their new value at
that point.

On `symmetryPlane`, `symmetry` and `wedge` patches the boundary value of a
gradient is the transformed cell gradient plus the normal snGrad
correction, which keeps tilted symmetry planes and wedges consistent with
OpenFOAM to round-off.

All fixedValue/zeroGradient/fixedGradient/mixed/inletOutlet variants share one
`MixedPatchField` implementation (refValue, refGrad, valueFraction), so one set
of kernels serves them. `empty` faces are dropped from every operator (they
are not in the per-cell face lists at all, so cell loops never visit them),
and vector equations skip the empty direction (OpenFOAM `solutionD`).

## Linear solvers (`fvSolution`)

`SolverControls` mirrors the solver dictionary: `solver`, `preconditioner`,
`smoother`, `tolerance`, `relTol`, `maxIter`, `minIter`, `nSweeps`, and the GAMG
keys `nCellsInCoarsestLevel`, `nPreSweeps`, `nPostSweeps`, `nFinestSweeps`,
`scaleCorrection`. Residuals use OpenFOAM's normalisation factor, so
"Initial residual" values are directly comparable with an OpenFOAM log.

| fvSolution | VelaCFD |
|---|---|
| `PCG`, `PBiCGStab` (`PBiCG` maps here), `smoothSolver`, `GAMG` | same names |
| `DIC`, `DILU` | multicolour DIC/DILU |
| v2412 `distributedDIC`, `distributedDILU` | multicolour DIC/DILU within each processor (v2412 also eliminates across processor faces: other iteration counts in decomposed runs, notice; the log prints v2412's names) |
| v2412 `parProfiling` solver | its `baseSolver`, without MPI timings (notice) |
| `diagonal`, `none`, `GAMG` preconditioners | same names |
| `GaussSeidel`, `symGaussSeidel`, `DILU` smoothers | multicolour Gauss-Seidel; a GAMG solve that diverges (ends at maxIter above its initial residual) is repeated by PCG or PBiCGStab with the sequential DIC/DILU, with a notice (`VELA_DIC_SEQUENTIAL_FALLBACK=0`: never) |
| GAMG `DIC`, `DICGaussSeidel` smoothers | CPU: block DIC (then multicolour Gauss-Seidel); GPU: multicolour Gauss-Seidel |
| smoothSolver `DIC` smoother | multicolour Gauss-Seidel |
| `type coupled; solver PBiCCCG;` (vector tolerances) | coupled PBiCCCG, `DILU`/`diagonal`/`none` |

`type coupled` (OpenFOAM's `fvMatrix::solveCoupled`) solves the components
of a vector equation as one system: preconditioned bi-conjugate gradients
whose step lengths sum over all components, every component normalised
and tested against its own `tolerance`/`relTol` entry (the solve stops when
all have converged). As in OpenFOAM, the matrix has one diagonal, with the
x component of the boundary's diagonal coefficients for every component
(different from a segregated solve on walls such as `slip`), and empty
directions are solved too. Other coupled solvers (`PBiCICG`, smoothers),
scalar fields, and meshes with cyclic or processor patches are refused.

### Stalled DIC/DILU solves

VelaCFD's DIC and DILU preconditioners are multicolour (parallel on a GPU),
which makes them weaker than OpenFOAM's natural-order factorisations. On
ordinary meshes that costs a few iterations; on extreme ones (the 0.5 mm,
strongly sheared ice cells of v2412's `windshieldDefrost`, with a
conductivity of about 3000) a `PCG`/`PBiCGStab` solve can stop at `maxIter`
far from the tolerance where OpenFOAM converges. GAMG does not rescue those
solves either. So when such a solve reaches `maxIter` without converging,
VelaCFD solves it again from the same initial guess with OpenFOAM's
sequential DIC/DILU (`sequentialDIC`, `sequentialDILU`, natural face order)
and the same controls, and reports one `approximated` notice for that
solver entry. The sequential sweeps run on one thread, so they are slow on
a GPU, but only for these solves. Solves that converge are unchanged (the
cost is one copy of the initial guess). `VELA_DIC_SEQUENTIAL_FALLBACK=0`
turns the fallback off. Coupled solves and GAMG are not affected.

### Diverging Gauss-Seidel solves

`smoothSolver` with `GaussSeidel` or `symGaussSeidel` sweeps in colour
order too. On a matrix that is not diagonally dominant (convection at
Courant numbers above 1) colour-order sweeps can diverge where OpenFOAM's
natural order converges: on the `rhoPimpleFoam` RAS cavity refined to 80x80
cells at `deltaT 0.0025`, `Ux` at step 29 grew without bound in 1000 sweeps,
and the run stopped on an unphysical temperature, while OpenFOAM's solve
took a few sweeps. So a Gauss-Seidel solve whose residual grows to 1000
times its initial one (it stops there), or that reaches `maxIter` above
its initial one, is solved again from the same initial guess with
`PBiCGStab` and `DILU` (parallel on a GPU, with the stalled-DILU fallback
above) and the same tolerances; only if that diverges too, in natural cell
order (one thread, slow on a GPU). The solver entry keeps the replacement
for the rest of the run, with one `approximated` notice. On the 80x80
cavity `PBiCGStab`/`DILU` ends as close to OpenFOAM as natural order does.
Solves that converge, or end at `maxIter` with a smaller residual than they
started with (as OpenFOAM's own sometimes do), are unchanged.
`VELA_DIC_SEQUENTIAL_FALLBACK=0` turns this off as well. Gate:
`gaussSeidelFallback` (run with `VELA_NATURAL_DIC=0`, since CPU builds sweep
small matrices in natural order by default). Both fallbacks matter mainly on GPU builds
and CPU runs with `VELA_NATURAL_DIC=0`.

### Choosing OpenFOAM's DILU order (`sequentialDILU`)

`preconditioner sequentialDILU;` (and `sequentialDIC`) can also be set in
a solver entry, to run OpenFOAM's order for that equation from the start.
It matters on some steady cases. On the v2412 tutorial
`heatTransfer/buoyantSimpleFoam/comfortHotRoom`, the first iteration solves
k and epsilon from residual 1 with one PBiCGStab iteration (relTol 0.1).
With the multicolour DILU that partial solution differs enough from
OpenFOAM's to send the run on a long detour: at the tutorial's end time
(3000 iterations) it is still far from v2412's state (U max 1.78 instead of
0.756, nut up to 16 times OpenFOAM's, k and epsilon residuals near 1e-3).
It is not a second steady state. Run on, the multicolour order reaches
v2412's state by about 6000 iterations, and v2412 itself, started from the
multicolour run's iteration 3000, moves back at the same rate. Neither
order meets the case's residualControl (1e-6) by iteration 3000. Vela then
prints a notice at the end of the run that lists the fields above their
targets, and which of them are no longer falling. With `sequentialDILU` for
k and epsilon only, the run follows v2412's faster path and reaches its
state within the 3000 iterations, as v2412 itself does decomposed on 4
ranks (gate `v2412ComfortHotRoom`).

It is not a general switch to OpenFOAM's results. In v1912's
coalChemistryFoam case with local time stepping (the `coal` gate's `lts`
case), `sequentialDILU` on the p solve makes the coal cloud's
devolatilisation leave v1912's at the fourth iteration, while the
multicolour order matches to 1e-12. The clouds there are chaotic in
round-off, in v1912 itself: a change of the initial T in its last digit
changes the result the same way in 10 of 20 v1912 runs. Either order is
then as close to OpenFOAM as OpenFOAM is to itself.

### Cached gradients (`cache`)

fvSolution's `cache { grad(U); }` (OpenFOAM `solution::cache`) is honoured
for gradients in the single-region solvers: `fvc::grad` of a listed field
stores its result and returns it again while the field keeps the event
number it was computed at, as v1912's `gradScheme::grad` does. A field's
event number changes when it is set or its boundary evaluated
(`correctBoundaryConditions`, `setInternal`), but not in the coefficient
update of matrix assembly, which v1912's `fvMatrix` constructor makes with
the event number kept. This matters where a condition changes its values in
that update: `pressureInletOutletVelocity` evaluates there, so in the
DTCHull tutorial the momentum equation's `grad(U)` is the one the turbulence
model cached in `validate()`, with the atmosphere's file values. Moving
meshes always recompute (v1912 deletes the cached field while the mesh
changes); `active false` turns caching off. Multi-region solvers still
recompute every gradient.

### Natural-order DIC/DILU on CPU (the CPU default below 25k cells)

On CPU builds the `DIC` and `DILU` preconditioners (and `GaussSeidel`
smoothing) of a matrix with fewer than 25,000 cells use OpenFOAM's own
factorisation, in the mesh's face order, instead of the multicolour one
(item 1 below); larger matrices keep the threaded multicolour order, which
is faster there on several threads (the break-even on 4 threads was about
25k cells). `VELA_NATURAL_DIC_CELLS` moves the limit, and
`VELA_NATURAL_DIC=1` or `0` forces one order for every size. Overset
solvers keep the multicolour order unless `VELA_NATURAL_DIC=1` is set. In a
decomposed run each processor decides by its own cell count. The iteration counts then follow
OpenFOAM's. It helps where the multicolour order converges poorly and the
serial sweeps cost little: a single core, small meshes, and structured or
stretched meshes, where the multicolour order is red-black. On the v2412
adjoint sbend tutorial (24k cells) a p solve takes about 150 PCG iterations
instead of 570, and the topology tutorial R_05x (13k cells) runs as fast as
OpenFOAM v2412 on one core (21 s for two optimisation cycles, against 29 s).
On large meshes with several threads the parallel multicolour sweeps win
(cavity 400x400 on 4 threads: 42 s against 56 s). That is why the
default switches to the multicolour order from 25k cells. A matrix whose faces are
not in OpenFOAM's order keeps the multicolour factorisation. GPU builds
always use the multicolour order. The two orders give results that differ
within the solver tolerances. Mostly that holds for whole runs too, but
a VoF alpha.water solve stopped at a loose absolute tolerance can settle
somewhere else in the colour order. Two OpenFOAM 14 tutorials on CPU
builds (both above 25k cells, so colour-ordered by default) were run to
their end in both orders, against OpenFOAM 14 and against OpenFOAM's own
spread with every tolerance and relTol 10x tighter:

- hotRadiationRoomFvDOM (104k cells, steady, converged in 914-918
  iterations in all runs): in the colour order the wall heat flux is
  within 0.13% of OpenFOAM's on every patch, and the temperatures are
  within 0.11 K. OpenFOAM's own spread is 0.05% and 0.15 K. The natural
  order matches OpenFOAM to 1.5e-4 K. The two orders end in the same
  place.
- DTCHull on a coarser mesh (105k cells, 4000 LTS iterations): the lift
  agrees within 0.003% in both orders. The colour order's drag settles
  0.6% from OpenFOAM's (-15.43 N against -15.34 N), where OpenFOAM's
  spread is 0.016% and the natural order 0.001%. The difference comes
  from the alpha.water solve (`symGaussSeidel`, `tolerance 1e-8`,
  `relTol 0`), which stops after about two sweeps. Started from the
  natural-order state, the colour order drifts back to the same drag
  within 300 iterations. Tightening the k and omega solves changes
  nothing, but an alpha.water `tolerance` of 1e-9 or 1e-10 brings the
  colour order's drag back to within 0.01% of OpenFOAM's. That costs 4
  or 5 sweeps per solve instead of 2, and 1-2% more run time on this
  case.

So wherever the sweeps run in the multicolour order (GPU builds, and CPU
builds above 25k cells), Vela solves the MULESCorr alpha predictor to
100x below the case's `tolerance`, and an `approximated` notice says so.
On DTCHull that gives the drag above for a few more sweeps per solve.
`VELA_ALPHA_COLOUR_TOL=0` keeps the case's tolerance. On a CPU build,
`VELA_NATURAL_DIC=1` instead reproduces OpenFOAM's sweeps exactly (on the
OpenFOAM 13 DTCHullMoving tutorial, U then matched to 4.5e-9). A GPU build
cannot sweep in that order. The natural order runs the same code as the
fvSolution name `sequentialDIC`, so the two give identical results on CPU
builds; `sequentialDILU` sweeps forward in neighbour order, as OpenFOAM's
DILU does, which rounds slightly differently. The natural order also avoids
a failure of the colour order: on the rhoPimpleFoam RAS cavity refined to
25.6k cells, colour-order symGaussSeidel diverges on Ux at step 18 where
OpenFOAM converges.

The same default runs the `GaussSeidel` and `symGaussSeidel` sweeps of
`smoothSolver`, and the Gauss-Seidel smoothing of `GAMG` on every level
(decided by the fine matrix's size), in natural cell order, one cell after
another, as OpenFOAM does. On the OpenFOAM 13 pitzDailySteady tutorial
(12k cells) the GAMG change is small: it converges in 285 to 287 SIMPLE
iterations against OpenFOAM's 285, and takes 1155 to 1168 p V-cycles
against 1153 (1189 to 1196 in the multicolour order), about 3.5% slower
per iteration on 1 thread and 1-3% on 4. On the v1912 pimpleFoam pitzDaily tutorial refined to 49k cells the
U, k and epsilon solves then take OpenFOAM's sweep counts (Ux 326 against
605 in 20 steps; OpenFOAM 326).

`VELA_NATURAL_DIC_BLOCKS` runs the DIC/DILU factorisation (not the Gauss-Seidel sweeps) in parallel: the cells
are split into contiguous index ranges (`threads`: one per OpenMP thread;
`n8`: 8 ranges whatever the thread count; a number: ranges of that many
cells), each range is factorised and swept in face order, and the faces
between ranges are left out, as processor faces are in a decomposed
OpenFOAM run. A few large ranges keep most of the natural order's gain;
many small ones lose it. With one range per thread on 4 threads, PCG with
DIC on p against the multicolour order: pitzDaily 2.2x faster (158
against 290 iterations), bump2D (aspect ratio 166k) 10x (65 against 944),
pitzDaily pimple at 196k cells 1.6x, where the serial natural order was
0.7x, turbulentFlatPlate (210k cells, aspect ratio 20k) 2.1x, damBreak at
145k cells 1.6x, hotRoom at 108k cells 1.2x. With `threads` the
factorisation depends on the thread count (so do the parallel sums of
every solver already); `n8` gives the same factorisation at any thread
count and was 1.2x to 4.4x faster than the multicolour order on the same
cases.

### GAMG DIC block size on large 3-D meshes

On CPU builds the finest level's DIC smoother blocks (item 1 below) hold
at least the widest front of cells (the most cells at one distance from
where a Cuthill-McKee order starts; a well-numbered mesh's cell numbers
advance front by front too). They are doubled from 1024 cells until they
do, and stay at most a sixteenth of the level. On a large 3-D mesh a
1024-cell block is only part of one front, so the couplings from front
to front, the strongest across flat cells, never fall inside a block.
v2412 DTCHull (846k cells, widest front 19k, 32k-cell blocks): its first
3 steps take 78 pressure V-cycles instead of 317 (OpenFOAM v2412: 72) and
27 s instead of 34 s on 4 threads. OpenFOAM 14 wave3D (3.2M cells, 37k,
64k-cell blocks): 30 instead of 155 in the first step (OpenFOAM 14: 87),
49 s instead of 81 s. planeChannel (2.7M cells, 4.5k): 98 instead of 103
in 3 steps, and a 1M-cell cavity 208 instead of 216. 2-D meshes (pitzDaily, damBreak) keep
1024-cell blocks. The block size depends only on the mesh, so results do
not depend on the thread count. `VELA_GAMG_DIC_BLOCK`, when set, is used
on every level as given.

### GAMG on meshes with scattered cell numbers

On CPU builds GAMG follows the mesh instead of its cell numbers on levels
where the numbering scatters neighbours (`VELA_GAMG_LOCAL_ORDER=1`, the
CPU default; `0` turns it off; GPU builds keep it off unless set, because
in their colour order, run on a CPU build, it cost up to 25% more time on
nozzleFlow2D and forcedUpstreamWave although it saved V-cycles; it has not
been timed on a GPU). On such a level more than half
the internal faces join cells more than a 1024-cell run apart, and over
1.4 times as many as along a Cuthill-McKee order of the cells (on 3-D
meshes a Cuthill-McKee front is wider than a run, so even a good order
crosses many runs: well-numbered 3-D meshes reach 1.27, DTCHull after
`renumberMesh`, and OpenFOAM 14's refined wave3D 1.58). On such a level
the DIC smoother blocks (item 1 below) are cut from the Cuthill-McKee
order, and the finest level is agglomerated in that order, so its
aggregates, and the coarse cells numbered as they are made, follow the
mesh. Meshes from `refineMesh` or `extrudeMesh` are often numbered like
this, and pairwise agglomeration (OpenFOAM's too) then makes poor
aggregates while 1024-cell blocks drop most couplings. On the OpenFOAM 13
wave tutorial (14.5k cells) with a tolerance of 1e-12 the first pcorr
solve stops at 1000 V-cycles at 1e-6 by default, takes 42 V-cycles with
the switch and 709 or more in OpenFOAM 13 (33 after `renumberMesh`), and a
time step takes 0.27 s instead of 3.3 s. On forcedUpstreamWave the four p
solves of a step take 51, 35, 41 and 32 V-cycles instead of 151, 94, 93
and 82 (OpenFOAM 13: 79, 40, 38, 29). GPU builds get the agglomeration
part (wave tutorial in colour order: 102 V-cycles instead of over 1000).
Levels numbered well, such as blockMesh meshes, are left as they are, so
pitzDaily and airFoil2D give the same results with and without the
switch; there the Cuthill-McKee order would cost V-cycles (pitzDaily
agglomerated in it: 1904 instead of 993). `VELA_GAMG_LOCAL_ORDER=2`
applies the order on every level. Results do not depend on the thread
count, and differ from those without it within the solver tolerances.
On a GPU build, or with any OpenFOAM solver, `renumberMesh` on such a
mesh gives the same gain for every solver.

## GPU-motivated differences from OpenFOAM

These change iteration counts slightly but not the converged solution:

1. **Multicolour ordering for DIC/DILU and Gauss-Seidel.** OpenFOAM's sweeps
   are sequential in cell order. VelaCFD colours the matrix graph (2 colours on
   hex meshes) and sweeps one colour at a time in parallel. As a DIC/DILU
   preconditioner this red-black order can take several times OpenFOAM's
   PCG iterations on structured or stretched meshes. CPU builds use
   OpenFOAM's order by default (above); `VELA_NATURAL_DIC=0` selects the
   multicolour order there too.
2. **GAMG.** Agglomeration follows OpenFOAM's pairwise matching (one pass
   per level, about 2x coarsening, alternating the cell order between
   levels). Faces are weighted as OpenFOAM's `faceAreaPair` (the default)
   weighs them, |Sf/sqrt(|Sf|) * (1, 1.01, 1.02)|: the square root of the
   area, with a slight preference by direction that breaks ties between
   faces of equal area (without it the face order decides, and on uniform
   block meshes the aggregates come out shaped differently from
   OpenFOAM's; the squareBend tutorial's loosely solved epsilon went
   negative and the run stopped). `faceAreaWeights magnitude` in a GAMG
   solver dictionary (a VelaCFD extension; `VELA_GAMG_FACE_WEIGHTS=magnitude`
   for every GAMG entry that doesn't set it) uses the plain areas |Sf| instead, as VelaCFD did
   before. With the Gauss-Seidel smoother used on GPUs it needs 5-7% fewer
   p V-cycles on pitzDaily refined 3x and 9x (110k and 990k cells), but
   3.7x fewer at 20x (4.9M cells: 90/61/39/34/37 V-cycles in the first five
   SIMPLE iterations against 338/216/98/149/118; OpenFOAM v1912 itself needs
   312/199/65/124/113 there). The fields differ from the default's by far
   less than VelaCFD's other deviations make them differ from OpenFOAM's
   (pitzDaily 3x and 9x after 100 SIMPLE iterations, 40 pimpleFoam steps:
   p within 2e-4 of its maximum, against 2e-3 to 5e-3 from OpenFOAM v1912;
   k-epsilon 10-20x closer to each other than to OpenFOAM). Or by matrix-coefficient magnitude
   (`agglomerator algebraicPair`); on the pitzDaily cases face areas need
   15-30% fewer V-cycles. The agglomeration is computed once from the first
   matrix and reused. Coarse level k runs
   `min(nPostSweeps + postSweepsLevelMultiplier*(k-1), maxPostSweeps)`
   smoothing sweeps (OpenFOAM's defaults: 2, 1 and 4). Coarse levels that
   are not fused are smoothed block-locally: one kernel per sweep, in which
   each thread block runs the colours of its own 512 cells with block
   barriers and reads neighbours in other blocks from the previous sweep
   (Jacobi coupling between blocks, as between processors in a parallel
   OpenFOAM run; deterministic). A multicolour sweep would be one kernel
   per colour (about 6 on coarse levels). On an A100 this needs 13% fewer
   V-cycles at 1M cells and is 6% faster per SIMPLE iteration;
   `VELA_GAMG_BLOCK_GS=0` restores multicolour sweeps, where the multiplier
   then only applies on fused levels. The GAMG smoothers `DICGaussSeidel`
   and `DIC` run OpenFOAM's DIC sweeps (r = D⁻¹(b - Ax) through the
   incomplete-Cholesky factor, x += r; for `DICGaussSeidel` followed by the
   Gauss-Seidel sweeps) in natural cell order within blocks of 1024
   consecutive cells, leaving out the couplings between blocks as a
   decomposed OpenFOAM run leaves out those between processors. Each
   thread block substitutes its cells wavefront by wavefront. A
   multicolour DIC would lose most of what makes DIC strong: on pitzDaily
   r3 transient (110k cells) the p solves take 771 V-cycles over 18 time
   steps with block DIC, 4727 with Gauss-Seidel alone and 629 in
   OpenFOAM, and the CPU run takes 2.2x less time. Fused levels (at most
   1024 cells) keep Gauss-Seidel. This is the default on the CPU backend
   only: the wavefronts are nearly sequential on such meshes (about 460 per
   1024-cell block), and on an A100 the same case ran 3x slower per time
   step (6x fewer V-cycles at 18x the cost each; 11x slower at 990k
   cells), so GPUs run both smoothers as Gauss-Seidel unless
   `VELA_GAMG_DIC=1`. `VELA_GAMG_DIC=0` turns it off on the CPU too,
   `VELA_GAMG_DIC_BLOCK` sets the block size and `VELA_GAMG_DIC_LEVELS=n`
   limits it to the n finest levels. The V-cycle
   is OpenFOAM's (post-smoothing only by default, correction scaling with
   its Jacobi step, no scaling of the coarsest correction). The coarsest
   level is solved with a dense inverse instead of PCG: Gauss-Jordan with
   partial pivoting in one GPU thread block up to 256 cells, host LU above
   (at most 1024 cells). All levels from the first one with at most 1024
   cells down to the coarsest run as one single-block kernel per V-cycle
   (and per coefficient update) instead of ~16 kernels per level, so the
   level-count target is `max(nCellsInCoarsestLevel, 32)`
   (`max(nCellsInCoarsestLevel, 128)` with `VELA_GAMG_FUSE_CELLS=0`, which
   turns fusion off; any other value sets the cell limit). The scaling
   factors stay on the device, so a V-cycle never waits for the host and is
   replayed as one CUDA graph. `mixedPrecision yes;` in a GAMG solver
   entry (or in its `preconditioner` sub-dictionary) is a VelaCFD
   extension that runs the V-cycles on single-precision copies of the level
   matrices, halving their memory traffic. The GAMG or Krylov iteration
   around them, with its residuals and convergence test, stays in double
   precision, so the answer still meets the tolerance; iteration counts
   are usually unchanged (pitzDaily at 12k and 1M cells: identical). Off by
   default and ignored in single-precision builds.
   GAMG solvers and GAMG preconditioners with the same hierarchy settings
   (smoother, sweeps, agglomeration, coarsest level, mixed precision) on
   the same matrix structure, such as `p_rgh`, `p_rghFinal` and `pcorr`,
   share one hierarchy: each solve updates it from its own matrix and
   starts its V-cycles from zero, so the results are unchanged and the
   coarse matrices and work vectors are kept once (on a 353k-cell
   interFoam wave case, 1.13 GB peak instead of 1.44 GB together with the
   cuts below). `VELA_GAMG_SHARE=0` gives every solver its own. Levels
   smoothed by DIC alone keep no colour-ordered copy of their
   coefficients, which only Gauss-Seidel sweeps read.
   `krylovAcceleration yes;` in a GAMG solver entry (or
   `VELA_KRYLOV_ACCELERATION=1` for every GAMG entry that doesn't set it) is a VelaCFD
   extension that solves symmetric matrices with PCG preconditioned by
   GAMG instead of with GAMG alone (asymmetric matrices keep GAMG). The CG
   iteration around the V-cycles cuts their number several-fold when the
   multicolour smoother converges slowly (pitzDaily r3 transient with
   `DICGaussSeidel`: 3151 V-cycles become 783 PCG iterations with one
   V-cycle each). The answer meets the same tolerances but does not follow
   OpenFOAM's iteration path, so it is off by default and reported as a
   notice. It uses `nVcycles 1` unless `nVcycles` is set, and one
   smoothing sweep before and after the coarse correction on every level
   unless `nFinestSweeps`, `nPostSweeps` or `maxPostSweeps` is set
   (pitzDaily r3 transient on an A100: 1.34x the PCG iterations, 1.61x
   faster per step, 44.3 to 27.5 ms). With an explicit
   `preconditioner GAMG` the GAMG settings may sit in the
   `preconditioner` sub-dictionary, and `nVcycles` defaults to 2 as in
   OpenFOAM.
   `solverSelection auto;` in a GAMG solver entry (or
   `VELA_SOLVER_SELECTION=auto` for every entry) lets VelaCFD choose those
   extensions by the system: `krylovAcceleration` on symmetric systems of
   at least 10000 cells over all processes solved to `relTol` 0.02 or
   tighter (PIMPLE's p and pFinal), and `faceAreaWeights magnitude` from
   2 million cells (`VELA_AUTO_KRYLOV_MIN_CELLS`,
   `VELA_AUTO_WEIGHTS_MIN_CELLS`). The rules come from an A100 sweep of
   pitzDaily at 12k, 110k, 1M and 4.9M cells: Krylov acceleration made the
   pimpleFoam steps 1.7x, 2.2x and 1.5x faster at 12k, 110k and 1M cells
   but slowed simpleFoam's loose (relTol 0.1) solves by up to 1.4x below
   4.9M cells; magnitude weights made simpleFoam at 4.9M cells 1.44x
   (laminar) and 1.15x (k-epsilon) faster and changed the smaller cases by
   less than 5%. Smaller or looser systems, asymmetric ones, and any setting
   the entry gives itself keep OpenFOAM's iteration path, so such cases
   give the same bits as `solverSelection exact`. A switch is reported as
   a notice. CPU builds never switch `krylovAcceleration` on by
   themselves (`VELA_AUTO_KRYLOV_MIN_CELLS` or the entry still can): on 4
   CPU threads plain GAMG was as fast or faster on every case measured,
   1.66x on turbulentFlatPlate (210k cells, aspect ratio 20k, relTol
   0.01), 1.40x on simpleFoam motorBike (354k), 1.30x on pimpleFoam
   pitzDaily (12k) and 1.10x at 196k, with the same residuals. The default is `auto`; `solverSelection exact;` (or
   `VELA_SOLVER_SELECTION=exact`) keeps OpenFOAM's iteration path on every
   system. The OpenFOAM validation gates pin `exact` and the
   `solverSelection` gate checks that `auto` converges to OpenFOAM's
   answer.
   `VELA_PCG_GAMG=1` likewise swaps the preconditioner of every PCG entry
   (DIC, FDIC, diagonal or none) for GAMG with one V-cycle, on systems
   of at least 20000 cells over all processes (`VELA_PCG_GAMG_MIN_CELLS`;
   below that a V-cycle costs more than the iterations it saves). On large
   pressure systems DIC-preconditioned CG can take hundreds of iterations
   to reach a tight final tolerance (damBreak refined to 57k cells: up to
   500 iterations per `p_rghFinal` solve, 230 in OpenFOAM; with GAMG at
   most 26). Reported as a notice. `solverSelection auto` (the default)
   makes the same swap on PCG entries from 500000 cells over all
   processes (`VELA_AUTO_PCG_GAMG_MIN_CELLS`, 0 turns it off; any
   `VELA_PCG_GAMG` value decides instead): on an A100 it made
   buoyantPimpleFoam hotRoom 1.98x, 1.18x and 2.44x faster per step at
   256k, 484k and 1M cells and interFoam damBreak 1.29x faster at 1M, but
   slower at 20k (0.80x) and 180k (0.95x).
3. **Vector equations** solved with `smoothSolver` and a Gauss-Seidel
   smoother sweep all components in the same kernels and check their
   residuals with one reduction. A converged component is no longer
   updated, so every component gets exactly the result and iteration count
   of a separate solve. With GAMG, the components share the coarse
   off-diagonal coefficients (only the coarse diagonals and the coarsest
   inverse are recomputed per component), their initial residuals come
   from one pair of reductions, and their device loops are queued back to
   back with one copy of the results at the end; each component still gets
   exactly the result of a separate solve.
4. **Device-resident solver loops.** GAMG (with a dense coarsest level),
   PCG (any preconditioner that never waits for the host) and the
   Gauss-Seidel `smoothSolver` keep every scalar of their iteration
   (dot products, step lengths, residual, iteration count) on the device
   and decide on the device whether to iterate again. With CUDA 12.4+ the
   whole loop is one CUDA graph with a conditional while node; with older
   CUDA, the CPU backend or `VELA_PROFILE=3` the host runs the same body and
   reads a flag after each iteration. Arithmetic and reduction order are
   those of the host loops, so logs are identical. PCG on systems of at
   most 2560 cells (without coupled or processor patches) runs the whole
   solve as one single-block kernel instead: the preconditioned residual
   and the direction stay in shared memory in colour order, the matrix is
   read in its colour-ordered ELL layout, and the sums are taken in
   exactly the order of the multi-kernel reductions, with each multiply-add
   rounded as the multi-kernel kernels round it, so the results are the
   same bit for bit (about 10 µs per iteration instead of 13-56 µs on an
   A100). `VELA_PCG_FUSE_CELLS` sets the size limit (0 turns it off; off on
   the CPU backend, where the OpenMP reduction order differs).
5. **Least-squares gradient** uses the full `Cf - C` vector on boundary faces
   (exact for linear fields); OpenFOAM uses the patch-normal part.

Items 1 and 2 change the answer of a loosely converged solve. With a
tutorial's own tolerances, a transient run therefore differs from
OpenFOAM by about what those tolerances allow: the pisoFoam LES pitzDaily
tutorial (U `smoothSolver` to 1e-5, p GAMG with relTol 0.1, fixed inlet)
differs by 8e-4 in U after 20 steps, identically for `laminar` and
`SpalartAllmarasDDES`. Most of it comes from the U solve (with p at 1e-12 the
gap is still 8e-4; with U at 1e-12 it is 2e-4). With every solver at
1e-12 the same run matches to 1e-10, which the validation gates check.

Boundary `deltaCoeffs` follow OpenFOAM's `fvPatch::delta()` (normal distance
from the cell centre to the face).
