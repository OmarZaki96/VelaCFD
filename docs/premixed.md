# Premixed combustion: XiFoam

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
the tutorials' LaunderSharmaKE) and `alphat` must be present.

## Not yet supported

Refused: laminar flow and turbulence models without `k`/`epsilon`,
`transonic`, local time stepping, Crank-Nicolson time schemes and other
mixtures (`egrMixture`, `veryInhomogeneousMixture`). XiDyMFoam (moving
meshes) and XiEngineFoam are separate applications.

## Validation

`tests/combustion/xi_validation.sh` runs the tutorial
`XiFoam/RAS/moriyoshiHomogeneous` with OpenFOAM v1912 and with
`vela -strict` and compares U, p, T, Tu, b, Xi, Su and k, epsilon.
