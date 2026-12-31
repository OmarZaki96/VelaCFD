- Restarted v1912, v2412 and v2606 cases with `backward` time derivatives
  now match OpenFOAM. rhoReactingFoam and rhoReactingBuoyantFoam write and
  read the old level of every species (`<specie>_0`), which they ignored
  before (temperatures and species were wrong after the restart). All
  compressible and buoyant solvers also write and read `T_0`, as OpenFOAM
  does from the first restart on, so a second restart takes the right
  old-old energy and density (the pressure was 14% off in the test case).
