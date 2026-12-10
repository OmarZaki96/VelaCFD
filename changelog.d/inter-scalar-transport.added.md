- The `scalarTransport` function object in interFoam cases, including its
  two-phase form (`phase`: diffusivity only where the phase fraction is
  above 0.99, the `alphaPhiUn` flux, sources times the phase fraction) and
  its own `fvOptions` sources (in incompressible solvers). Validated with the
  `angledDuct` tutorial's object on damBreak
  (`tests/multiphase/openfoam_validation.sh`).
