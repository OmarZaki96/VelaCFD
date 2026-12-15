# Premixed combustion with obstacles: PDRFoam

`vela` runs cases whose `application` is `PDRFoam`: premixed and
partially premixed turbulent combustion in congested regions, with the
obstacles that are too small for the mesh represented by the
porosity/distributed resistance (PDR) model, as OpenFOAM v1912's PDRFoam.
The flame model is XiFoam's b-Xi model ([premixed.md](premixed.md)) with
PDR's sub-grid wrinkling.

## Case setup

The case is prepared as in the tutorial `flamePropagationWithObstacles`:
`blockMesh`, `changeDictionary`, `topoSet` and `PDRMesh -overwrite`. The
obstacle fields are read from where the mesh is (`constant/` when the mesh
is in `constant/polyMesh`, else the start time), as OpenFOAM does:

- `betav` (volume porosity), `Lobs` (obstacle length scale), `CT`
  (turbulence generation tensor), `Nv` and `nsv` (obstacle counts);
- `Aw` and `CR` (drag), with `PDRDragModel basic`;
- `B` with the `basicSubGrid` wrinkling models.

`constant/PDRProperties`:

- `PDRDragModel basic` (with `Csu`, `Csk`; `drag` on or off);
- `XiModel transport` with a `XiEqModel` and a `XiGModel`.
  XiEq models: `instability`, `basicSubGrid`, `SCOPEBlend` (with
  `XiEqModelL`, `XiEqModelH`), `Gulder`, `SCOPEXiEq`.
  XiG models: `instabilityG`, `basicSubGridG`, `KTS`.

`constant/combustionProperties` needs `laminarFlameSpeedCorrelation SCOPE`
with a `fuelFile` (relative to the case) holding `SCOPECoeffs`. The
thermophysical model is XiFoam's (`heheuPsiThermo`, `absoluteEnthalpy`),
and the turbulence model is the RAS model `PDRkEpsilon`.

## Algorithm

As v1912's PDRFoam:

- every time derivative is weighted by `betav`: continuity, momentum, `b`,
  `ft`, `ha`, `hau`, `Xi`, `k` and `epsilon`;
- the momentum equation is solved explicitly:
  `U = invA & (H - betav grad(p))` with `invA = inv(I A + Dcu)`, the drag
  tensor `Dcu` added to the diagonal coefficient `A`; the pressure
  equation is `betav ddt(psi, p) + div(phiHbyA) - laplacian(rho invA, p)`
  (a tensor diffusivity);
- per outer iteration: momentum, the multivariate weights (with `Xi`),
  `Db = muEff` (the diffusivity of `b`, `ft`, `ha` and `hau`), `b` (once
  ignited), `ft`, `hau` (once ignited), `ha`, the pressure correctors;
  turbulence on the final iteration;
- the time step obeys both `maxCo` and the flame Courant number of the
  flame-speed flux.

`PDRkEpsilon` adds the obstacle generation `GR` (drag) to `k` and
`1.5 Cmu^0.75 GR sqrt(k)/(C4 Lobs)` to `epsilon`. It updates `nut` only:
`alphat` keeps the value it gets at the start, as in v1912 (PDRFoam's
equations diffuse with `Db`, not `alphat`).

## Pressure-relief baffles

`activePressureForceBaffleVelocity` on a wall patch (for `U`) opens a
baffle made of that wall and a `cyclicPatch` pair on the same faces. Once
per time step, at the momentum equation, the pressure difference across
the cyclic (area-weighted, divided by the wall area; or the force with
`forceBased`) is compared with `minThresholdValue`; once it is exceeded,
`openFraction` grows by `min(deltaT/openingTime, maxOpenFractionDelta)`
per step, within [1e-6, 1 - 1e-6]. The face areas of both cyclic halves
become `openFraction` times their initial areas and the wall's
`1 - openFraction` (with `opening` false, the other way round). The open
fraction is written with `U`, so a restart continues from it. The same
condition, and `activeBaffleVelocity`, also run in pimpleFoam and
simpleFoam (see [numerics](numerics.md)).

## Not yet supported

Refused: other drag, Xi and flame-speed models, other turbulence models,
the sensible enthalpy, MRF, fvOptions, time schemes other than Euler, and
PDRFoamAutoRefine (the case's `dynamicMeshDict` is ignored, as PDRFoam
does).

## Validation

`tests/combustion/pdr_validation.sh` prepares the tutorial with OpenFOAM's
utilities and runs it for 4 ms, the same with the baffle threshold lowered
so that it opens, and a restart of that run, against OpenFOAM v1912: the
fields agree to about 1e-12, the open fraction to 1e-13. The gate solves to
tight tolerances and makes the scalars upwind: with the tutorial's
uniform initial fields, a limiter would be decided by round-off, and at the
tutorial's tolerances the two codes' solver paths leave 1e-9 differences
in `k`.
