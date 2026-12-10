- CI on `main` keeps only the newest waiting run: a run that has started
  still finishes, but merges in quick succession no longer queue a full run
  each, which held pull request checks for hours. The OpenFOAM gate jobs may
  run up to 120 minutes.
