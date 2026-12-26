- `solverInfo` with a field pattern such as `(".*")` now writes a column
  group for every solved field the pattern matches (it wrote a header with
  no columns), and the residuals it writes and publishes are rounded to the
  controlDict `writePrecision`, as OpenFOAM's solver performance dictionary
  keeps them.
