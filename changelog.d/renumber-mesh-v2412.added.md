- `vela renumberMesh` on OpenFOAM v2412 cases: v2412's Cuthill-McKee order
  (neighbours queued by ascending degree), its log with the field list and
  timings, `-no-fields`, `-renumber-method CuthillMcKee`, the v2412 written
  forms of the patch types it constructs and of the hexRef8 files; field
  files carry the plain time as location. Gate `renumberMesh2412`.
