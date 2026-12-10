- CI reuses OpenFOAM's results on pull requests when the case and the
  OpenFOAM package are unchanged (`ci/openfoam-gates/of_cache.py`: the key
  is every file of the case, the solver's arguments and the OpenFOAM
  version). Runs on `main` always run OpenFOAM and save fresh results;
  parallel runs, coupled cases and cases that include files from outside
  the case are never cached.
