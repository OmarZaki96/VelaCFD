- `vela refineMesh` cuts through vertices and retries bad cuts the way
  OpenFOAM v2412's refinementIterator does (dropped loops warned about and
  cut again on the refined mesh, `refinedCells` in v2412's hash order):
  every step of the v2412 `refineFieldDirs` tutorial now matches v2412,
  logs included. Gate `refineMesh2412` has two new sheared-block cases.
