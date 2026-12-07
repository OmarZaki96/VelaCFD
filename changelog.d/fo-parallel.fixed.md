- Function objects and solvers that set a field's cell values no longer
  drop its ghost-cell slots (`VolField::setInternal`): with cyclic or
  processor patches the next ghost update wrote past the end of the array.
- Decomposed runs write the values of the cells across on processor patches
  (OpenFOAM's `patchNeighbourField`), not the interpolated face values.
- `columnAverage`: `kqRWallFunction` patches follow the averaged cell
  values, as OpenFOAM.
- Empty ascii field lists (a patch with no faces on a processor) are written
  `nonuniform 0()`, as OpenFOAM writes them at run time.
- `vtkWrite` patch point values (`interpolate yes`) used face centres in the
  solver's face numbering, which differs from the mesh's on processor
  meshes.
