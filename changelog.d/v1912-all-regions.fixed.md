- v1912 `decomposePar` and `reconstructPar` accept `-allRegions` and
  `-region`, as OpenFOAM v1912 does (multiRegionHeater's own `Allrun` stopped
  there): each region's own `system/<region>/decomposeParDict` and its
  `regions` entry, the regions of `constant/regionProperties`, the time's
  `uniform` directory on reconstruction. v1912 `decomposePar` also writes
  mapped patches' groups (`2(wall mappedPatch)`) and generic patch-field
  entries token by token, as OpenFOAM v1912 does.
