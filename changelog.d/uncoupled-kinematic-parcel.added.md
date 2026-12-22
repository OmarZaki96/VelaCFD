- `uncoupledKinematicParcelFoam`: a kinematic particle cloud moved through a frozen compressible flow (`hePsiThermo`:
  `rho = psi p` and `thermo:mu`), with `stochasticDispersionRAS` from kEpsilon-family or kOmegaSST fields. Matches
  OpenFOAM v1912 bit for bit (`tests/lagrangian/uncoupled_kinematic_validation.sh`).
