- Removing finished parcels (evaporated, escaped, stuck) now compacts the
  cloud on the device instead of copying every parcel array to the host and
  back each step. On the aachenBomb spray gate this cuts per-step copies from
  about 2 MB to 0.3 MB, with identical results.
