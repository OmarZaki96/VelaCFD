- OpenFOAM v2412 implicit cyclicAMI coupling (`useImplicit true` on the
  pressure's cyclicAMI patches): the overlaps of the two sides are matrix
  faces with the owner side's coefficients, as v2412's assembled matrix
  has them, and the neighbour-side fluxes follow. The simpleFoam
  implicitAMI tutorial matches v2412. Gate `implicitAmi2412`.
