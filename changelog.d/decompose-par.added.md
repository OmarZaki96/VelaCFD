- `vela decomposePar` and `vela reconstructPar`: split a case into
  processor directories and join the fields back without OpenFOAM
  installed. Methods simple, hierarchical and manual; meshes, addressing,
  zones, sets, fields and `-cellDist` output match OpenFOAM v1912 file for
  file (tests/utilities/openfoam_validation.sh, section decompose).
