- cellVolumeWeight overset stencils compute the cell overlaps in one
  parallel pass before the donor walk by default. Results are bitwise the
  same as before (checked on nine cellVolumeWeight cases, serial and on two
  processors); on an A100, twoSimpleRotors (overInterDyMFoam, the one case
  measured) ran 36% faster per step. `VELA_OVERSET_BATCH=0` turns it off.
