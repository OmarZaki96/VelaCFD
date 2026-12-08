- Laplacian mesh motion: the cell-motion boundary values on faces that are
  not parallelograms are now the face-centre interpolation of the point
  values, as in OpenFOAM v1912, not the plain point average (the motion
  differed by up to 5e-4 relative on skewed boundary faces).
