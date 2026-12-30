# Transonic aerofoil validation: RAE 2822 case 9

This page checks VelaCFD's pressure-based compressible solvers on a steady
transonic aerofoil, the kind of external flow an aircraft user starts with:
the RAE 2822 at Mach 0.734 with a shock on the upper surface. It compares
VelaCFD with OpenFOAM v1912 on the same meshes and settings, both with the
wind-tunnel measurements, and three meshes with each other.

**In short.** VelaCFD gives OpenFOAM's answer: to round-off over the first
steps, and the same lift and drag statistics after thousands of iterations on
the two meshes run in both codes. The method itself is weak at this Mach
number in both codes:

- `rhoSimpleFoam` with `transonic yes` either diverges (floating-point error
  in OpenFOAM and VelaCFD alike) or, with the dissipative settings that keep
  it alive, never settles and gives the wrong lift.
- `rhoPimpleFoam` with local time stepping (`localEuler`) is the route that
  works. It needs a bounded second-order scheme on the transonic pressure
  term (`div(phid,p) Gauss limitedLinear 1`), a Courant number of 0.5 or less
  (0.25 on the finest mesh), and some 5,000 to 12,000 iterations, and the
  shock then cycles (the lift swings by about ±0.05) instead of converging
  fully.
- `rhoCentralFoam` with local time stepping barely moves in 20,000 steps on
  this wall-resolved mesh.
- On the finer meshes the lift comes out about 13 % above the measured
  0.803, and the drag about 40 % above 0.0168, while published SST results
  on similar grids (NASA TM-20210016636) land within 2 % of the measured
  lift.

So VelaCFD can be used for transonic aerofoils today with the settings
below, at the cost and robustness of OpenFOAM, but for accurate lift and
drag at these conditions neither code matches the published SST results.
See
[What a density-based implicit solver would take](#what-a-density-based-implicit-solver-would-take).

## Case and data

| | |
|---|---|
| Aerofoil | RAE 2822, chord 1 m, model ordinates of AGARD AR-138 Table 6.1 |
| Flow | case 9 with the wind-tunnel corrections of the data base: Mach 0.734, incidence 2.79°, Reynolds number 6.5 million, 255.56 K |
| Gas | air as a perfect gas, Cp 1005 J/(kg K), molar mass 28.9, Sutherland viscosity |
| Turbulence | k-omega SST, freestream turbulence intensity 0.05 %, nut/nu = 1 at the far field; fully turbulent (the experiment fixed transition at 3 % chord) |
| Measured | lift coefficient 0.803, drag coefficient 0.0168, surface pressure coefficient |

Sources:

- P. H. Cook, M. A. McDonald, M. C. P. Firmin, "Aerofoil RAE 2822 - Pressure
  Distributions, and Boundary Layer and Wake Measurements", in *Experimental
  Data Base for Computer Program Assessment*, AGARD AR-138, 1979. Ordinates
  (Table 6.1), case 9 conditions and pressure distribution.
- Corrected case 9 conditions: the 2nd International Workshop on High-Order
  CFD Methods, case C2.2, <https://cfd.ku.edu/hiocfd/case_c2.2.html>.
- Measured lift and drag of case 9 as quoted from AR-138 by the Ansys Fluent
  verification manual, VMFL017.
- The pressure coefficients as distributed with the SU2 test cases
  (`rans/rae2822/RAE2822_case9_experimental.plt`).

## Meshes

`tests/solvers/rae2822_mesh.py <case> <level>` writes VelaCFD's own C-grid
straight as a polyMesh, one cell thick (empty front and back). The far field
is 50 chords away. Level L multiplies the cell counts by 1.5^L and divides the
first cell height by 1.5^L:

| Level | Cells | Cells along each surface | Cells off the wall | First cell (chord) | y+ |
|---|---|---|---|---|---|
| 0 | 10,752 | 80 | 48 | 6e-6 | 1.2 at most, 0.7 on average |
| 1 | 24,192 | 120 | 72 | 4e-6 | below 1 |
| 2 | 54,432 | 180 | 108 | 2.7e-6 | below 1 |

`checkMesh` passes on all three (the span aspect ratio is flagged, as on any
one-cell-thick 2-D mesh). `tests/solvers/rae2822_case.py` writes the case
files.

## Settings that work

`rhoPimpleFoam` with local time stepping, one outer corrector:

```
// system/fvSchemes
ddtSchemes { default localEuler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1;
              grad(U) $limited; grad(k) $limited; grad(omega) $limited; grad(e) $limited; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind limited;
    div(phi,e) Gauss linearUpwind limited;
    div(phi,K) Gauss linearUpwind limited;
    div(phi,Ekp) Gauss linearUpwind limited;
    div(phi,k) Gauss upwind;
    div(phi,omega) Gauss upwind;
    div(phid,p) Gauss limitedLinear 1;
    div(phiv,p) Gauss limitedLinear 1;
    div((phi|interpolate(rho)),p) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}

// system/fvSolution
PIMPLE
{
    transonic yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    maxCo 0.5;                 // 0.25 on the finest mesh
    rDeltaTSmoothingCoeff 0.5;
    rDeltaTDampingCoeff 0.5;
    maxDeltaT 1;
    pMinFactor 0.1; pMaxFactor 2;
}
relaxationFactors { equations { ".*" 1; } }
```

The far field takes `freestreamVelocity` and `freestreamPressure`, with
`inletOutlet` for T, k and omega. Run in VelaCFD exactly as in OpenFOAM:

```bash
python3 tests/solvers/rae2822_mesh.py rae2822 1
python3 tests/solvers/rae2822_case.py rae2822 lts 10000 --maxco 0.25
vela -case rae2822
```

## Results

### VelaCFD against OpenFOAM

With the linear solvers converged to 1e-14, VelaCFD reproduces OpenFOAM
v1912 step by step on the 10,752-cell mesh: fields to 1e-11 over five
`rhoSimpleFoam` iterations, and to 5e-11 over three local time steps of
`rhoPimpleFoam` (the gate below). The turbulent viscosity differs by up to
6e-7 in a few wake cells right behind the trailing edge: there grad(U) is
taken of a nearly uniform 235 m/s field across 1e-5-chord cells, which loses
about four digits of the round-off (the wall distance is identical in both
codes, and k and omega agree to 1e-11 in those cells).

With the usual loose linear solver tolerances (GAMG relTol 0.01) the two
codes take different solver paths from the first step (lift differs by 3e-3
after 10 steps), and the unsteady shock then makes the runs drift apart. They
still settle into the same limit cycle with the same statistics:

| Mesh | Steps, Courant number | Mean lift (range), OpenFOAM | Mean lift (range), VelaCFD | Mean drag, OpenFOAM | Mean drag, VelaCFD |
|---|---|---|---|---|---|
| 10,752 cells | 3,000, 0.5 (last 1,000) | 0.831 (0.79 to 0.85) | 0.830 (0.78 to 0.87) | 0.023 | 0.023 |
| 24,192 cells | 7,000 to 8,000, 0.25 (last 3,000) | 0.855 (0.79 to 0.91) | 0.843 (0.79 to 0.89) | 0.023 | 0.024 |

### Against the measurements and published SST results

| | Lift | Drag | Upper shock (x/c) |
|---|---|---|---|
| Measured (AR-138 case 9) | 0.803 | 0.0168 | 0.575 |
| SST, NASA TM-20210016636, 320x64 to 1280x256 grid, Mach 0.730 | 0.817 to 0.801 | 0.0159 to 0.0157 | |
| OpenFOAM, 10,752 cells (mean of the cycle) | 0.831 | 0.023 | 0.60 |
| OpenFOAM, 24,192 cells | 0.855 | 0.023 | 0.62 |
| OpenFOAM, 54,432 cells (12,000 steps, Courant 0.25) | 0.907 (0.87 to 0.95) | 0.023 | 0.59 |

The shock position is taken from one snapshot of the cycle (the mid-point of
the pressure rise aft of x/c 0.2). Surface pressure, the same snapshots:

| x/c | Upper, measured | Upper, 10,752 cells | Upper, 54,432 cells | Lower, measured | Lower, 54,432 cells |
|---|---|---|---|---|---|
| 0.05 | -1.20 | -1.18 | -1.24 | 0.34 | 0.48 |
| 0.20 | -1.08 | -1.13 | -1.26 | -0.06 | -0.03 |
| 0.40 | -1.21 | -1.19 | -1.29 | -0.32 | -0.28 |
| 0.50 | -1.29 | -1.27 | -1.26 | -0.18 | -0.12 |
| 0.55 | -1.12 | -1.20 | -1.44 | -0.10 | -0.02 |
| 0.60 | -0.63 | -0.63 | -0.69 | -0.01 | -0.09 |
| 0.65 | -0.49 | -0.31 | -0.58 | 0.06 | 0.11 |
| 0.80 | -0.21 | -0.10 | -0.08 | 0.23 | 0.27 |

What this says:

- The lower surface and the suction plateau ahead of the shock are close
  to the measurements on every mesh.
- The lift grows with mesh refinement, from 0.83 to 0.91, where the NASA
  SST computations converge down to 0.80. On the finer meshes the
  pressure-based solution has about 13 % too much lift, a shock a little
  aft of the measured one, and 40 % too much drag (0.023 against 0.0168:
  the cycling shock adds wave drag). The coarse mesh is closest to the
  measurement only because it smears the shock.
- Changing the Mach number to NASA's 0.730 changes the coarse-mesh lift by
  less than the cycle's own swing.

### Robustness

| Route | Result, in both codes |
|---|---|
| `rhoSimpleFoam` transonic, `limitedLinear 1` on the pressure term | floating-point error within 3 iterations from a uniform start, and within 1 to 1,600 iterations even when started from the converged local-time-stepping answer (4 combinations of relaxation 0.3 to 0.7, consistent yes and no, GAMG or PBiCGStab for p) |
| `rhoSimpleFoam` transonic, upwind pressure term (as in the squareBend tutorial) | the only setting that survives: relaxation 0.3 everywhere, `consistent yes`. After 2,000 iterations the lift still swings between 0.38 and 1.1, with continuity errors that don't fall |
| `rhoPimpleFoam`, local time stepping, upwind pressure term | stable, but the smeared suction peak gives lift 0.63 |
| `rhoPimpleFoam`, local time stepping, `limitedLinear 1` | the settings above. Courant 0.5 works on 10,752 cells; on 24,192 cells three of four runs (two in each code, at two solver tolerances) stopped with an unphysical energy after 700 to 1,700 steps; Courant 0.25 works on 24,192 and 54,432 cells. Courant 2 and 5 diverge at once |
| `rhoCentralFoam`, local time stepping, Kurganov flux | lift 0.23 after 20,000 steps: the explicit step limited by the 1e-6 wall cells barely moves the far field |

Which run survives at Courant 0.5 on the finer mesh depends on round-off,
not on the code: with the default tolerances VelaCFD stopped and OpenFOAM
didn't, and with ten times tighter linear solves it was the other way round.

### Cost

One core, 10,752 cells: 0.148 s per local time step in both codes, 0.041 s
(VelaCFD) and 0.043 s (OpenFOAM) per `rhoSimpleFoam` iteration. The
54,432-cell run took 12,000 steps, 2 h 17 min on two cores in OpenFOAM.

## Gate

`tests/solvers/transonic_rae2822_validation.sh` (gate `transonicRae2822`)
builds the 10,752-cell mesh and runs both codes from the uniform start
with the linear solvers converged to 1e-14: five `rhoSimpleFoam` transonic
iterations (upwind pressure term, relaxation 0.3, the only setting that
survives) and three `rhoPimpleFoam` local time steps with `limitedLinear 1`.
Fields and forceCoeffs output must agree to 1e-8 (nut to 1e-6). The
must-fail control runs VelaCFD with `transonic no`.

## What a density-based implicit solver would take

The pressure-based solvers treat the shock through the transonic pressure
equation, with a convection term whose scheme has to be bounded and second
order at the same time, and with local time steps bounded by the convective
Courant number. That is why they need thousands of iterations, stop on the
finer meshes above Courant 0.25, and never settle completely. Solvers built
for this flow (such as SU2 or the HiSA solver for OpenFOAM) are density
based and implicit. A VelaCFD one would need:

1. **Fluxes.** An upwind flux of the coupled (rho, rho U, rho E) system
   (Roe, HLLC or AUSM+-up) with MUSCL reconstruction and a limiter, and
   low-Mach preconditioning for the stagnation regions. The face
   reconstruction and limiters of `rhoCentralFoam` can be reused.
2. **Implicit pseudo-time stepping.** Local time steps at Courant numbers of
   10 to 1000, through an approximate flux Jacobian (first-order, block 5x5
   per face) solved by LU-SGS or by a few GMRES iterations preconditioned
   with it, with Courant ramping and a residual-based CFL controller.
3. **Turbulence.** The SST or Spalart-Allmaras equations solved after each
   flow update with the same local time step (loosely coupled), reusing the
   existing models.
4. **Boundary conditions.** A characteristic (Riemann-invariant) far field,
   ideally with a point-vortex correction for lift, plus walls, symmetry
   and inlets and outlets in conservative form.
5. **GPU kernels.** Assembly of the block Jacobian and the LU-SGS sweeps or
   matrix-free products on the device, following the existing coupled
   block solvers.
6. **Validation.** This case, case 10 (shock-induced separation), the ONERA
   M6 wing and a subsonic flat plate, against measurements and published
   results.

Estimate: about four to six weeks of focused work in three pull requests
(explicit fluxes and far field first, then the implicit solver, then
turbulence coupling, GPU kernels and validation). It would be a VelaCFD
solver of its own, not a port of an OpenFOAM one, so OpenFOAM case files
would need a new `application` name and fvSolution dictionary for it.
