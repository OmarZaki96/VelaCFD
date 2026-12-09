# Engine flow: coldEngineFoam

`vela` runs `coldEngineFoam` cases: cold (non-reacting) compressible flow in
an engine cylinder whose mesh follows a piston. The solver is selected
from `application coldEngineFoam;` in `system/controlDict`.

## Case layout

- `constant/engineGeometry` describes the mesh motion and the engine time:
  - `engineMesh layered;` the only supported engine mesh. Points below the
    piston plus `pistonLayers` (default 0) move with the piston; points
    between there and the deck (the lowest point of the `cylinderHead`
    patch) are stretched linearly; points above the deck stay. The patches
    `piston`, `liner` and `cylinderHead` must exist. (`engineMesh static`
    is refused: OpenFOAM v1912 itself aborts on it, as it has no mesh flux.)
  - `engineType freePiston;` the user time is the run time and the piston
    position is `pistonPositionTime`, any Function1 of time (a `table` in
    the tutorial). `crankConRod` (crank-angle time) is refused for now.
- `constant/thermophysicalProperties`: `hePsiThermo` (the solver needs a
  psiThermo), e.g. a `reactingMixture` with one inert specie as in the
  tutorial; `constant/turbulenceProperties`: any RAS or LES model Vela
  supports on moving meshes.

## Algorithm (as v1912)

Each time step moves the mesh first: from the second move of a run, the
flux is made absolute with the old mesh flux before the points move and
relative with the new one after (the first move of a run, also after a
restart, keeps the flux as read). Then the continuity equation, and the
PIMPLE loop: momentum predictor (no relaxation), then per corrector the
energy equation (sensible internal energy or enthalpy, with `dpdt` and the
kinetic energy terms) and XiFoam's legacy pressure equation
(`ddt(psi, p)` form with `ddtCorr` on `rhoUf`); `dpdt = ddt(p) -
div(meshPhi, p)`; turbulence last. rho is not reset from the thermo at the
end of the step. On a restart rho is not read: it starts from
`thermo.rho()`.

The log prints `Engine time = <t> s`, the piston `deltaZ`, the clearance
and the piston speed, and `logSummary.<startTime>.dat` gets one row per
step: time, volume-averaged pressure, temperature and `u' = sqrt(2k/3)`.
Written fields include `meshPhi`, `rhoUf`, `dpdt` and the moved points
(`<time>/polyMesh/points`).

## Validation

`tests/combustion/engine_validation.sh` runs the freePiston tutorial
against v1912 with tight linear solvers to 2 ms: fields agree to about
1e-10, points and `logSummary` to round-off; a restart from 1 ms agrees
the same. With `pistonLayers 0.002` the points still agree to round-off
but the fields part at about 1e-12 from the second step and reach about
1e-7 at 2 ms; OpenFOAM given random round-off noise stays at 1e-10, so a
small difference remains in the rigidly moving layers (open). Must-fail
controls and a binary determinism check are included. With the tutorial's
loose solvers (relTol 0.1) the codes differ at about 1e-3, because the
DIC/DILU preconditioners differ after one sweep.
