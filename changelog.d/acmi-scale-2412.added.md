- OpenFOAM v2412 cyclicACMI forms: the time-varying `scale` of a pair
  (pimpleFoam, simpleFoam), v2412's split of a face's area between the
  coupled and nonOverlapPatch faces, and the wall distance's "more cyclic
  than wall" faces. TJunctionSwitching, which Vela ran without its scale
  (U 0.77 off), now matches v2412; oscillatingInletACMI2D goes from 3e-9 to
  6e-11. Gate `acmiScale2412`.
