- `vela setAlphaField` on OpenFOAM v2412 cases: v2412's implicit functions
  (plane, sphere, cylinder, sin, ellipsoid, paraboloid, composedFunction)
  and cutCellIso arithmetic, so the field matches v2412 to the last bit,
  with `invert` and v2412's log. Gate `setAlphaField2412`; all 8 tutorial
  calls are identical.
