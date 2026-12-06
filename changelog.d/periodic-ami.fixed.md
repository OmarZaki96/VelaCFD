- Cell centres and volumes keep the sign of a face pyramid that a moving
  mesh has turned inside out, as OpenFOAM v1912 does (Vela clamped it to
  zero, moving that cell's centre).
- AMI overlaps below 1e-6 of a face are judged against the owner patch's
  face on both sides of the pair, as v1912 does (the neighbour side used its
  own face, so a sliver overlap could be kept on one side only).
