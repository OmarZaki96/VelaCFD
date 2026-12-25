- Opt-in `VELA_PARALLEL_CELL_VALUE_CORRECTION=1` moves coupled clouds with
  `cellValueSourceCorrection on` in parallel, estimating the sources of the
  parcels before each one from the last step's cell sources and the parcel's
  rank in its cell. Off by default (the default stays identical to OpenFOAM);
  a notice marks the run as approximated. Results are repeatable and
  independent of the thread count.
