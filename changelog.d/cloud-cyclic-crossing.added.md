- Lagrangian clouds now cross plain `cyclic` patches as OpenFOAM v2412 does
  (`particle::hitCyclicPatch`), translational and rotational (the parcel
  velocity turned by the patch transform), in serial, restarted and
  decomposed runs (`processorCyclic` patches), and `DPMFoam` runs on
  `cyclic` patches in v2412 cases. Before, a cloud on a mesh with `cyclic`
  patches stopped. cellPoint interpolation next to cyclics adds the other
  side's point values as OpenFOAM does (rotated on rotational cyclics).
  Still refused with a message: pair collisions and MPPIC parcels on cyclic
  patches, and cellPoint interpolation across cyclics in a decomposed run.
