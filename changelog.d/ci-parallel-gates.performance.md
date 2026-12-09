- CI runs the OpenFOAM validation gates in parallel: vela is built once
  (with ccache on pull requests), and the 38 gates run on four runners,
  three at a time, listed in `ci/openfoam-gates/gates.toml`. The utilities
  and solver gates are split by case group (`VELA_CASES` /
  `VELA_SKIP_CASES`). Every gate still runs on every PR; runs on `main`
  build without the cache. The CUDA compile jobs use ccache too.
