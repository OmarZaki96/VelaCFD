- Decomposed OpenFOAM 13 non-conformal couples: each process stitches only
  the faces around the couples (and the cells next to their original
  faces) after a move, and gathers only those faces' moved points, instead
  of the whole mesh's geometry and points. Results are unchanged to the last
  bit; the host cost per move now follows the couples' size, not the mesh's.
