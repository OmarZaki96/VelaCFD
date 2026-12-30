- Decomposed runs of v1912, OpenFOAM 13 and 14 cases: after a turbulence field
  is bounded, the processor boundaries keep the values from before (clipped)
  until the field's next evaluation, as in those versions, also across a
  restart. v2412 evaluates them at once.
