- reactingParcelFoam: two-way coupled reacting clouds (`coupled yes`). The
  droplets' evaporated mass, momentum and sensible enthalpy enter the
  carrier's continuity, pressure, momentum, species and energy equations,
  with OpenFOAM's explicit or semi-implicit source schemes, and are written
  as `<cloud>:rhoTrans_<specie>`, `:UTrans`, `:UCoeff`, `:hsTrans` and
  `:hsCoeff`. Validated against OpenFOAM v1912 on the parcelInBox tutorial
  made two-way (droplet to 1e-8, carrier to 4e-11 at 0.5 s).
