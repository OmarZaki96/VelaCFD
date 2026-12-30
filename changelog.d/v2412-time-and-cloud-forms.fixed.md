- OpenFOAM v1912/v2412 cases now write `uniform/time` in OpenFOAM's form
  (the value at 18 digits, the steps at the write precision, a blank line
  after each entry), write the empty `uniform/functionObjects/functionObjectProperties`
  at every write time when no function object stores anything, and leave
  the patch interaction block out of a cloud's OutputProperties when its
  model is `none`, as OpenFOAM does.
- `vela redistributePar -reconstruct` on a v2412 case joins clouds as v2412
  does: parcels located again in the whole mesh, coordinates and positions
  of class `Cloud<passivePositionParticle>`, empty clouds left out. The
  v2412 IO/fileHandler tutorial's reconstruction is now identical to
  v2412's apart from the held `oriented` flux line.
