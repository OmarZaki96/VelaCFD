- rhoReactingBuoyantFoam (v1912 to v2606) no longer runs the model of `constant/radiationProperties` by
  itself: OpenFOAM's has radiation only through the `radiation` fvOption, which is now supported there.
- The `radiation` fvOption is evaluated after the energy equation has updated the wall temperatures, as in
  OpenFOAM. With heated walls the incident radiation was up to 1.6% off in reactingFoam.
