- fieldMinMax in decomposed runs (OpenFOAM v1912 and v2412 cases): the file
  now has OpenFOAM's `processor` column after each location and the log says
  "on processor N"; processor patches are scanned with the neighbour cells'
  values as OpenFOAM does, so an extreme next to a lower-numbered processor
  is reported there, at the neighbour cell's centre; the log's cell numbers
  were wrong next to processor patches.
