# Engine flow: coldEngineFoam and XiEngineFoam

`vela` runs `coldEngineFoam` cases, cold (non-reacting) compressible flow in
an engine cylinder whose mesh follows a piston, and `XiEngineFoam` cases,
premixed or partially premixed combustion (XiFoam's b-Xi model, see
[premixed.md](premixed.md)) in the same kind of cylinder. The solver is
selected from `application` in `system/controlDict`.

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
    the tutorial).
  - `engineType crankConRod;` (the default) the user time is the crank
    angle in degrees, `6 rpm` degrees per second, and the piston follows
    the crank and connecting rod (`conRodLength`, `bore`, `stroke`,
    `clearance`, `rpm`). The times of `system/controlDict` and the time
    directory names are crank angles, as in OpenFOAM; the ignition
    `start` and `duration` of `constant/combustionProperties` are crank
    angles too. Function objects work in crank angles as in OpenFOAM
    (`timeStart`, `timeEnd`, runTime intervals, and a coded object's
    `timeToUserTime`/`userTimeToTime`/`setDeltaT`, e.g. kivaTest's
    `setDeltaT`); with crank-angle time only `coded` and `momentum` are
    accepted so far.
- `constant/thermophysicalProperties`: coldEngineFoam needs `hePsiThermo`,
  e.g. a `reactingMixture` with one inert specie as in the tutorial;
  XiEngineFoam needs `heheuPsiThermo` with the mixtures XiFoam supports; `constant/turbulenceProperties`: any RAS or LES model Vela
  supports on moving meshes.

## Algorithm (as v1912)

Each time step moves the mesh first. The flux is left as the previous step
left it: v1912's layered engine mesh looks the flux up in the engine time's
registry, where it is not registered, so it never makes it absolute and
relative around the move. Then the continuity equation, and the
PIMPLE loop: momentum predictor (no relaxation), then per corrector the
energy equation (sensible internal energy or enthalpy, with `dpdt` and the
kinetic energy terms) and XiFoam's legacy pressure equation
(`ddt(psi, p)` form with `ddtCorr` on `rhoUf`); `dpdt = ddt(p) -
div(meshPhi, p)`; turbulence last. rho is not reset from the thermo at the
end of the step. On a restart rho is not read: it starts from
`thermo.rho()`.

XiEngineFoam runs XiFoam's step on the moving mesh: after the move and
the continuity equation, each PIMPLE iteration solves the momentum
predictor (not relaxed), ft, b, the unburnt and the mixture energy, then
the same pressure equation as coldEngineFoam; at the end of the step
`rho = thermo.rho()`.

coldEngineFoam logs `Engine time = <t> s` (degrees with crankConRod) (XiEngineFoam `Crank angle =
<theta> CA-deg`), the piston `deltaZ`, the clearance
and the piston speed, and `logSummary.<startTime>.dat` gets one row per
step: time, volume-averaged pressure, temperature and `u' = sqrt(2k/3)`
(XiEngineFoam adds `1 - mean b`).
Written fields include `meshPhi`, `rhoUf`, `dpdt` and the moved points
(`<time>/polyMesh/points`).

## Validation

`tests/combustion/engine_validation.sh` runs the freePiston tutorial
against v1912 with tight linear solvers to 2 ms: fields agree to about
1e-10, points and `logSummary` to round-off; a restart from 1 ms and a
case with `pistonLayers 0.002` (rigidly moving layers) agree the same.
Must-fail controls and a binary determinism check are included. With the
tutorial's loose solvers (relTol 0.1) the codes differ at about 1e-3,
because the DIC/DILU preconditioners differ after one sweep.

`tests/combustion/xi_engine_validation.sh` runs the XiEngineFoam tutorial
kivaTest (converted by kivaToFoam) from -180 to -170 CA-deg, the same
with the ignition moved to -178 CA-deg so a flame kernel grows during the
run, and a restart from -175: fields agree to about 1e-10. The gate gives
ft upwind in the multivariate selection: ft is uniform, so its
limitedLinear01 limiter is decided by round-off and would make any two
codes part at about 1e-4.
