- OpenFOAM 13 non-conformal couples in decomposed runs, static or moving
  (incompressibleFluid): `vela decomposePar` writes OpenFOAM 13's
  `nonConformalProcessorCyclic` patches, every process stitches the whole
  mesh and keeps its part, the stitched faces between processes are coupled
  through a halo, and the face fields are mapped across each new stitch with
  the two sides exchanged between processes. A rotating couple on 2, 3, 4
  and 6 processors matches OpenFOAM 13's serial run to round-off.
  `vela reconstructPar` writes the moved points of a decomposed moving mesh.
  Gate `foundationNonConformal` gains a 2-processor and a 3-processor case.
