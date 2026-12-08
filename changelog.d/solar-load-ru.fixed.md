- solarLoad: sunlight absorbed by walls whose `qr` is not coupled
  (`wallCoupled false`, the default, and non-wall patches) now heats the
  cells next to them, as OpenFOAM's `Ru` energy source; it was dropped, so
  temperatures stayed too low. The solar gate gains a case that compares
  the flow (finUncoupled: T 5e-10 against v1912).
- solarLoad shading: a ray towards the sun that crosses an opaque wall
  exactly through an edge shared by two of its triangles is now blocked
  (round-off made both triangles miss it, lighting faces v1912 shades).
