- Fires over burning panels now follow OpenFOAM v2412 and v2606: the gas
  released by the pyrolysis region enters the flame through `mappedFlowRate`,
  and a restart reads `phiGas`. Vela followed v1912, where that flow is zero,
  so the panel's fuel was missing from the gas.
- The first energy step of a pyrolysis region follows v2606, and the mass
  fractions of its solids are divided by their sum at the start, as in all
  OpenFOAM versions.
- Film evaporation takes the vapour fraction on the wall, not in the cell
  next to it.
