- OpenFOAM 14 cases: reversible reactions no longer take OpenFOAM 13's lower
  limit of the equilibrium constant, `transonic` runs have no
  pressure-gradient flux through patches with fixed velocity and pressure
  (supersonic inlets), and the film pressure of impinging drops is never
  negative. Chemistry restricted to a `cellZone` is refused; it ran in every
  cell before.
- v2606 cases: `buoyantSimpleFoam` limits the density to `rhoMin` and
  `rhoMax`, `variableHeatTransfer` takes the effective viscosity,
  `chtMultiRegionTwoPhaseEulerFoam`'s Courant number includes the relative
  velocity of the phases, and `speciesSorption` reads `allowDesorption` and
  writes `adsorbedMass<specie>`.
- `chtMultiRegionSimpleFoam` cases (every OpenFOAM.com version): `rhoMin` and
  `rhoMax` limit the density of a fluid region. They were ignored.
- `cubic`, `limitedCubic` and `limitedCubicV` on graded meshes follow v2606,
  and `cubic` OpenFOAM 14: the face value is the cubic through both cells.
  VelaCFD used the older versions' formula (up to 1% off in velocity after
  5 steps on a mesh graded 5 to 1; no difference on uniform meshes).
- v2606 cases on moving meshes: a gradient in fvSolution's `cache` is kept
  until the points move and updated in place, as v2606 does.
- OpenFOAM 13 and 14 cases: `swirlInletVelocity` without a `value` entry
  started from zero velocity; `omega`, `rpm` and the default `origin` and
  `axis` are now read. `timeVaryingMappedFixedValue` ignored `fieldTable` and
  did not read `dataDir`, `sample` or OpenFOAM 14's points per sample time.
- `flowRateOutletVelocity` and `swirlFlowRateInletVelocity` with
  `massFlowRate` and no `value` entry start from the density field; they
  started from `rhoOutlet` or `rhoInlet` and stopped without one.
- `matchedFlowRateOutletVelocity` without a `value` entry started from zero
  flow when its inlet had no `value` either, and from the inlet's `value`
  rather than its flow rate when it had one. With
  `volumetric false` it now starts from the density field; it stopped before.
  In v2412 and v2606 cases `uniformFixedGradient` without a `value` entry
  started without its gradient.
- Pressure solves with `fixedFluxPressure` patches on non-orthogonal meshes:
  the other patches (`zeroGradient`, `waveTransmissive`, `freestreamPressure`
  and other mixed conditions) were evaluated before the solve, which OpenFOAM
  does not do in any version. Up to 4e-4 in U (4e-3 with v1912 forms) in a
  buoyant case with one pressure correction, less with more. A
  `fixedFluxPressure` patch with a `gradient` but no `value` entry now starts
  from a zero gradient, as OpenFOAM's.
- Buoyant cases with symmetry, slip or wedge patches on
  non-orthogonal meshes: `p_rgh = p - rho*gh` gave these patches the
  expression's face values; OpenFOAM gives them the cell values. 1e-4 in U,
  k and epsilon in a small OpenFOAM 13 case.
- P1 radiation with `MarshakRadiationFixedTemperature` patches on
  non-orthogonal meshes: the patches start from `4 sigma Trad^4` whatever
  their `value` entry says, as OpenFOAM's (all versions). The incident
  radiation of the first solve was 2% to 50% off in small fires.
- `Maxwell` with several `modes` is refused; it ran with one mode when the
  single coefficients were given too.
- v2606 cases with `turbulentDigitalFilterInlet` print a notice: VelaCFD uses
  v2412's random sequence (same statistics, other fluctuations).
