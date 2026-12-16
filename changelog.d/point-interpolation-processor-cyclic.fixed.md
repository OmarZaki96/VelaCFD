- Cell-to-point interpolation in decomposed runs adds the coupled
  contributions in OpenFOAM v1912's order (collocated copies, then cyclic
  and processorCyclic sides, then the master copy's value), so points where
  a split cyclic meets a processor boundary get v1912's values.
