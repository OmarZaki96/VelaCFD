- Fields are named after their file, as OpenFOAM does, whatever the header's
  `object` says (the condensatingVessel tutorial's `0/U` has `object U.air;`,
  which made the momentum scheme lookup ask for `div(rhoPhi,U.air)`).
