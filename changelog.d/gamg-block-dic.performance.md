- CPU backend: the GAMG smoothers `DICGaussSeidel` and `DIC` now apply
  OpenFOAM's DIC sweeps (natural cell order within blocks of 1024 cells)
  instead of running as plain Gauss-Seidel. pimpleFoam pitzDaily at 110k cells
  needs 771 p V-cycles over 18 time steps instead of 4727 (OpenFOAM: 629) and
  runs 2.2x faster. GPUs keep Gauss-Seidel (`VELA_GAMG_DIC=1` opts in; it was
  3x slower on an A100); `VELA_GAMG_DIC=0` turns it off on the CPU.
