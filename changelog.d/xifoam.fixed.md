- Compressible solvers: after the continuity equation the density takes
  the cell value on symmetry and other constraint patches, and the kinetic
  energy K does too (OpenFOAM evaluates them); this changed results next to
  symmetry planes with more than one outer iteration or limited `div(phi,K)`.
- `symmetryPlane`/`symmetry` gradients of fields whose boundary values were
  not set by the condition (component fields) use the internal values, as
  OpenFOAM.
