# Premixed combustion: XiFoam, XiDyMFoam

`vela` runs cases whose `application` is `XiFoam`: premixed and
partially-premixed turbulent combustion with the Weller b-Xi flame
wrinkling model, as OpenFOAM v1912's XiFoam.

## Thermophysical model

`thermoType` must be `heheuPsiThermo` with `absoluteEnthalpy`, `janaf`
thermo, `perfectGas` and `const` or `sutherland` transport, and one of two
mixtures:

- `homogeneousMixture`: one regress variable `b` (1 unburnt, 0 burnt)
  between the `reactants` and `products` entries;
- `inhomogeneousMixture`: the mixture fraction `ft` and `b` with `fuel`,
  `oxidant` and `burntProducts` entries and
  `stoichiometricAirFuelMassRatio`. The reactants are fuel and oxidant at
  `ft`; the products hold the residual fuel `max(ft - (1 - ft)/stoic, 0)`.

The case needs `Tu` (unburnt-gas temperature) besides `T`. The unburnt
enthalpy `hau` takes its boundary types from `Tu`: `fixedValue` gives a
fixed enthalpy, `zeroGradient` and `fixedGradient` a gradient from the
unburnt mixture's Cp.

## constant/combustionProperties

- `laminarFlameSpeedCorrelation`: `constant` (`Su`) or `Gulders` with the
  `fuel`'s `GuldersCoeffs` and `equivalenceRatio` (homogeneous) or the
  local equivalence ratio from `ft` (inhomogeneous);
- `SuModel`: `unstrained`, `equilibrium` or `transport` (with `sigmaExt`);
- `XiModel`: `fixed`, `algebraic` or `transport` (with `XiCoef`,
  `XiShapeCoef`, `uPrimeCoef`);
- `ignite` and `ignitionSites` (`location`, `diameter`, `start`,
  `duration`, `strength`); the cells are the one holding the location and
  those whose centre is within half the diameter.

## Algorithm

As XiFoam: the continuity equation, then per outer iteration the momentum
predictor, `ft` (inhomogeneous), `b` with the flame-speed flux and the
ignition source, the laminar flame speed and flame wrinkling, the
unburnt enthalpy `hau` (once ignited), the enthalpy `ha`, and the pressure
correctors in reactingFoam's form without the relaxation, the pressure
limits and the final `rho = thermo.rho()`; turbulence on the final
iteration; `rho = thermo.rho()` after the loop. `ft`, `b`, `ha` and `hau`
share the multivariate scheme `div(phi,ft_b_ha_hau)`
(`multivariateSelection`): per face, the smallest limiter of the fields'
own schemes. The `01` forms of the limited schemes (`limitedLinear01`,
...) use upwind where a value is outside [0, 1].

The turbulence model must have `k` and `epsilon` (kEpsilon family, e.g.
the tutorials' LaunderSharmaKE) or be the LES model `kEqn`, whose
`epsilon = Ce k^1.5/delta` is taken as in v1912 (`delta` is 1e-15 on
uncoupled boundary faces, so the boundary epsilon there is huge and only
the cell values matter). `alphat` must be present.

## Not yet supported

Refused: laminar flow, RAS models without `epsilon` and LES models other
than `kEqn`,
`transonic`, local time stepping, Crank-Nicolson time schemes and other
mixtures (`egrMixture`, `veryInhomogeneousMixture`). XiEngineFoam (engine
meshes) is described in [engine.md](engine.md).

## XiDyMFoam (moving meshes)

`application XiDyMFoam` runs XiFoam on a mesh moved by
`constant/dynamicMeshDict` (`dynamicMotionSolverFvMesh` or
`dynamicMultiMotionSolverFvMesh`, with the same motion solvers as
pimpleFoam; see [moving meshes](solvers.md#moving-meshes)). As in v1912:

- the mesh moves once per time step, before the continuity equation and
  outside the PIMPLE loop; `div(rho*U)` for `correctPhi` is taken on the
  old mesh;
- `PIMPLE` reads `correctPhi` (default `yes`: the flux from `rhoUf` is
  corrected with the compressibility `psi`) and `checkMeshCourantNo`;
- the pressure corrector uses `ddtCorr(rho, U, rhoUf)` and makes
  `phiHbyA` relative; after the momentum and kinetic energy updates `rhoUf`
  takes the face interpolate of `rho U` and the normal part of the
  absolute flux;
- `dpdt` loses `div(meshPhi, p)` (`divSchemes` needs `div(meshPhi,p)`);
- the ignition cells and volumes are found again each time step on the
  moved mesh (a site whose location has left the mesh keeps its cells);
- `constant/g` must exist (it is read and unused).

`meshPhi` and `rhoUf` are written as in v1912.

## Validation

`tests/combustion/xi_validation.sh` runs the tutorial
`XiFoam/RAS/moriyoshiHomogeneous` with OpenFOAM v1912 and with
`vela -strict` and compares U, p, T, Tu, b, Xi, Su and k, epsilon.
Two XiDyMFoam cases derived from it move the mesh: a stretched box (one
wall moves out at 1 m/s, `displacementLaplacian`) and a translating box
(`solidBody` `linearMotion`); they match v1912 to about 1e-12 and 1e-9
(tolerance 1e-8).

The XiDyMFoam tutorial `annularCombustorTurbine` (inhomogeneous mixture,
LES `kEqn`, a rotor behind `cyclicAMI`, `cylindricalInletVelocity` inlet,
`waveTransmissive` outlet, Xi transport) runs as given apart from the
validation settings: an unrefined mesh, omega 200 rad/s (v1912 itself
fails at the tutorial's 2000 on that mesh), a smooth non-uniform initial U
and upwind scalars (the TVD limiters switch on round-off in uniform
fields), 20 steps of 2 us. It matches v1912 to about 1e-11, Xi to about
5e-9 (tolerance 1e-8).
