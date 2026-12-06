- GAMG smoothers `DICGaussSeidel` and `DIC` now apply OpenFOAM's DIC sweeps
  (natural cell order within blocks of 1024 cells) instead of running as plain
  Gauss-Seidel. pimpleFoam pitzDaily at 110k cells needs 771 p V-cycles over 18
  time steps instead of 4727 (OpenFOAM: 629). `VELA_GAMG_DIC=0` restores the
  previous behaviour.
