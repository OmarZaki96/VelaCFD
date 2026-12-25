- `vela ensemble`: the settings a case takes from its files (its OpenFOAM
  dialect, OpenFOAM 13 face-centre and number-reading rules, v2412 forms,
  relaxation time, RAS nutMaxCoeff, user time unit, ...) were kept once per
  process, so an ensemble that mixed OpenFOAM 13 or v2412 cases with v1912
  cases ran some cases with another case's rules, and the results differed
  from running each case alone. Each case now has its own settings, also in
  the threads it starts. Dictionaries and registries that solvers keep for a
  case (films, clouds, mapped-patch links, GAMG hierarchy sharing, region
  meshes) are per case as well; GAMG's sharing list, added after 0.8.0, could
  be changed by two cases at once. Affects 0.7.0 and 0.8.0 for ensembles
  that mix OpenFOAM versions or use relaxation factors that vary in time;
  other ensembles of v1912 cases gave the bytes of single runs. The
  ensemble gate now includes v2412 and OpenFOAM 13 cases.
