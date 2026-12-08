- The pressure reference (`pRefCell`) now uses the reference cell's
  diagonal without the coupled patches' coefficients, as OpenFOAM does. With
  non-matching `cyclicAMI` faces in a closed domain the level of `p` differed
  from OpenFOAM by up to about 1e-4 of its range; it now agrees to round-off.
