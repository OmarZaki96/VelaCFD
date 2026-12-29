- Flow-driven rigid-body and sixDoF mesh motion now run decomposed when the
  mesh has symmetry planes (OpenFOAM 13 `DTCHullMoving`): the plane normals,
  the patch edges and the point constraints are those of the whole patch, so
  a 2-processor run matches OpenFOAM 13's serial run.
- `prghTotalPressure` accepts the `psi none; gamma ...;` entries that
  OpenFOAM 13's `decomposePar` and `foamFormatConvert` write.
