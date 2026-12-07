- `vela setFields`: OpenFOAM's setFields without OpenFOAM installed. Reads
  system/setFieldsDict (defaultFieldValues and regions) and supports the
  cell sources boxToCell, rotatedBoxToCell, sphereToCell, cylinderToCell,
  labelToCell, cellToCell, zoneToCell, nearestToCell, fieldToCell,
  nbrToCell and faceToCell, and the face sources boxToFace, patchToFace,
  labelToFace, faceToFace, zoneToFace, normalToFace and cellToFace.
  Internal and boundary values match OpenFOAM v1912 on 20 tutorials and
  on every source and boundary-condition rule tested
  (tests/utilities/openfoam_validation.sh).
