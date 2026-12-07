- Written meshes and fields follow OpenFOAM's layout more closely: boundary
  entries in OpenFOAM's order (nFaces and startFace before the patch
  type's own entries), points with at least 10 significant digits,
  `oriented` before internalField, and one-face patch values written as
  `uniform`.
