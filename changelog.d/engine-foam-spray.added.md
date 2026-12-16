- `engineFoam` (OpenFOAM v1912's spray engine solver): sprayFoam on a layered
  engine mesh with a crank-angle time. Injection times (SOI, duration and
  Function1 table times) are read in crank-angle degrees, as OpenFOAM does.
  The solver also writes the engine summary (`logSummary.<start>.dat`).
  Validated against OpenFOAM on the kivaTest engine with aachenBomb's spray,
  including a restart.
